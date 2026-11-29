use super::{storage_entry, GpuPairForceModel, GpuParams};
use crate::error::{ModenaError, Result};
use crate::system::System;
use bytemuck::{Pod, Zeroable};
use wgpu::{util::DeviceExt, BufferUsages};

mod energy;
use energy::EnergyHistory;

const STEPS_PER_SUBMISSION: usize = 256;

const VERLET: &str = r#"
@group(0) @binding(0) var<uniform> params: array<vec4<f32>, 2>;
@group(0) @binding(1) var<storage, read_write> position: array<f32>;
@group(0) @binding(2) var<storage, read_write> velocity: array<f32>;
@group(0) @binding(3) var<storage, read> force: array<f32>;

fn reduce_displacement(displacement: f32, edge: f32) -> f32 {
    var remainder = abs(displacement);
    if ((bitcast<u32>(remainder) & 0x7f800000u) == 0x7f800000u) {
        return displacement;
    }
    // Subtract powers of two times the edge to retain the remainder when the
    // quotient is too large to keep its low bits in f32.
    var tile = edge;
    let half_displacement = 0.5 * remainder;
    while (tile <= half_displacement) {
        tile *= 2.0;
    }
    while (tile >= edge) {
        if (remainder >= tile) {
            remainder -= tile;
        }
        tile *= 0.5;
    }
    return select(remainder, -remainder, displacement < 0.0);
}

@compute @workgroup_size(64)
fn kick_drift(@builtin(global_invocation_id) gid: vec3<u32>) {
    if (gid.x >= u32(params[0].x)) { return; }
    for (var axis = 0u; axis < 3u; axis += 1u) {
        let i = 3u * gid.x + axis;
        let v = velocity[i] + params[0].z * force[i];
        let edge = params[1][axis];
        var displacement = params[0].y * v;
        if (abs(displacement) >= edge) {
            // Full cells can be discarded before the sum rounds away the position.
            displacement = reduce_displacement(displacement, edge);
        }
        let p = position[i] + displacement;
        velocity[i] = v;
        position[i] = p - edge * floor(p / edge);
    }
}

@compute @workgroup_size(64)
fn kick(@builtin(global_invocation_id) gid: vec3<u32>) {
    if (gid.x >= u32(params[0].x)) { return; }
    for (var axis = 0u; axis < 3u; axis += 1u) {
        let i = 3u * gid.x + axis;
        velocity[i] += params[0].z * force[i];
    }
}
"#;

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct IntegratorParams {
    // Atom count, timestep, half-kick factor and kinetic velocity scale.
    step: [f32; 4],
    cell: [f32; 4],
}

/// Bytes uploaded and mapped through the resident state API.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ResidentTransfers {
    pub uploaded_bytes: u64,
    pub readback_bytes: u64,
    pub compute_submissions: u64,
}

/// Energies and scalar virial reduced on the device after a complete step.
///
/// Values are in reduced units and are widened from the device's f32 sums.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ResidentEnergy {
    pub kinetic: f64,
    pub potential: f64,
    pub virial: f64,
}

/// An explicit observation of one completed resident step, in reduced units.
#[derive(Debug)]
pub struct ResidentSnapshot {
    pub step: usize,
    pub positions: Vec<f32>,
    pub velocities: Vec<f32>,
    pub forces: Vec<f32>,
    pub potential: f64,
    pub kinetic: f64,
    pub virial: f64,
}

/// Resident f32 velocity Verlet for homogeneous, unconstrained Lennard-Jones.
pub struct GpuResidentNve {
    model: GpuPairForceModel,
    n: usize,
    mass: f64,
    step: usize,
    position: wgpu::Buffer,
    velocity: wgpu::Buffer,
    force: wgpu::Buffer,
    aux: wgpu::Buffer,
    staging: wgpu::Buffer,
    pair_group: wgpu::BindGroup,
    verlet_group: wgpu::BindGroup,
    kick_drift: wgpu::ComputePipeline,
    kick: wgpu::ComputePipeline,
    energy_history: EnergyHistory,
    transfers: ResidentTransfers,
}

fn buffer(device: &wgpu::Device, label: &str, count: usize, usage: BufferUsages) -> wgpu::Buffer {
    device.create_buffer(&wgpu::BufferDescriptor {
        label: Some(label),
        size: (count * std::mem::size_of::<f32>()) as u64,
        usage,
        mapped_at_creation: false,
    })
}

fn bind_group<const N: usize>(
    device: &wgpu::Device,
    layout: &wgpu::BindGroupLayout,
    buffers: [&wgpu::Buffer; N],
) -> wgpu::BindGroup {
    let entries = std::array::from_fn::<_, N, _>(|i| wgpu::BindGroupEntry {
        binding: i as u32,
        resource: buffers[i].as_entire_binding(),
    });
    device.create_bind_group(&wgpu::BindGroupDescriptor {
        label: Some("modena resident bind group"),
        layout,
        entries: &entries,
    })
}

fn dispatch(
    encoder: &mut wgpu::CommandEncoder,
    pipeline: &wgpu::ComputePipeline,
    group: &wgpu::BindGroup,
    n: usize,
) {
    let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor {
        label: Some("modena resident force or Verlet"),
        timestamp_writes: None,
    });
    pass.set_pipeline(pipeline);
    pass.set_bind_group(0, group, &[]);
    pass.dispatch_workgroups((n as u32).div_ceil(64), 1, 1);
}

fn invalid(message: &str) -> ModenaError {
    ModenaError::Config(format!("resident GPU NVE: {message}"))
}

fn read_f32<T>(
    device: &wgpu::Device,
    staging: &wgpu::Buffer,
    byte_count: u64,
    read: impl FnOnce(&[f32]) -> T,
) -> Result<T> {
    let slice = staging.slice(..byte_count);
    let (sender, receiver) = std::sync::mpsc::channel();
    slice.map_async(wgpu::MapMode::Read, move |result| {
        let _ = sender.send(result);
    });
    device
        .poll(wgpu::PollType::wait_indefinitely())
        .map_err(|error| invalid(&format!("device poll failed: {error}")))?;
    receiver
        .recv()
        .map_err(|error| invalid(&format!("mapping channel failed: {error}")))?
        .map_err(|error| invalid(&format!("readback map failed: {error}")))?;
    let result = slice
        .get_mapped_range()
        .map(|bytes| read(bytemuck::cast_slice(&bytes)));
    staging.unmap();
    result.map_err(|error| invalid(&format!("readback range failed: {error}")))
}

impl GpuResidentNve {
    /// Maximum atom count supported by the resident all-pairs integrator.
    pub const MAX_ATOMS: usize = 8192;

    /// Upload initial state and enqueue the step-zero force evaluation.
    /// `None` indicates device unavailability.
    pub fn new(
        system: &System,
        sigma: f64,
        epsilon: f64,
        cutoff: f64,
        dt: f64,
    ) -> Result<Option<Self>> {
        let n = system.n();
        let edge = system.box_size.size.0;
        if !(1..=Self::MAX_ATOMS).contains(&n)
            || system.box_size.is_triclinic()
            || system.constraint_count() != 0
            || system.species.len() != n
            || system.species.iter().any(|&species| species != 0)
            || system.masses.len() != n
            || system.positions.len() != 3 * n
            || system.velocities.len() != 3 * n
        {
            return Err(invalid(&format!(
                "requires a fixed orthorhombic single-species state of 1 to {} free atoms",
                Self::MAX_ATOMS
            )));
        }
        let narrowed_epsilon = epsilon as f32;
        if !epsilon.is_finite()
            || epsilon < 0.0
            || !narrowed_epsilon.is_finite()
            || (epsilon > 0.0 && narrowed_epsilon == 0.0)
        {
            return Err(invalid(
                "epsilon must be nonnegative and representable in f32",
            ));
        }
        let epsilon = narrowed_epsilon;
        let [sigma, cutoff, dt, mass, bx, by, bz] = [
            sigma,
            cutoff,
            dt,
            system.masses[0],
            edge[0],
            edge[1],
            edge[2],
        ]
        .map(|value| value as f32);
        if [sigma, cutoff, dt, mass, bx, by, bz]
            .into_iter()
            .any(|v| !v.is_finite() || v <= 0.0)
            || [bx, by, bz].into_iter().any(|v| v <= 2.0 * cutoff)
            || system.masses.iter().any(|&m| m != system.masses[0])
        {
            return Err(invalid("requires positive representable parameters, equal masses and edges exceeding twice the cutoff"));
        }
        if [sigma * sigma, cutoff * cutoff]
            .into_iter()
            .any(|value| !value.is_finite() || value <= 0.0)
        {
            return Err(invalid(
                "squared sigma and cutoff must be positive and representable in f32",
            ));
        }
        let half_kick_scale = 0.5 * dt / mass;
        if !half_kick_scale.is_finite() || half_kick_scale <= 0.0 {
            return Err(invalid("half-kick scale is unrepresentable"));
        }
        let positions: Vec<f32> = system
            .positions
            .iter()
            .enumerate()
            .map(|(i, &x)| x.rem_euclid(edge[i % 3]) as f32)
            .collect();
        let velocities: Vec<f32> = system.velocities.iter().map(|&v| v as f32).collect();
        if positions.iter().chain(&velocities).any(|v| !v.is_finite()) {
            return Err(invalid("initial position or velocity is unrepresentable"));
        }
        if velocities.iter().any(|&v| !(dt * v).is_finite()) {
            return Err(invalid("initial unforced displacement is unrepresentable"));
        }
        let Some(model) = GpuPairForceModel::new(sigma.into(), epsilon.into(), cutoff.into())
        else {
            return Ok(None);
        };
        let device = &model.device;
        let params = GpuParams {
            n: n as f32,
            bx,
            by,
            bz,
            ..model.params
        };
        if !params.u_rc.is_finite() || !params.f_rc.is_finite() {
            return Err(invalid("shifted-force constants are unrepresentable"));
        }
        model
            .queue
            .write_buffer(&model.uniform, 0, bytemuck::bytes_of(&params));
        let kinetic_scale = (f64::from(mass) * 0.5).sqrt() as f32;
        let integration = IntegratorParams {
            step: [n as f32, dt, half_kick_scale, kinetic_scale],
            cell: [bx, by, bz, 0.0],
        };
        let uniform = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("modena resident Verlet parameters"),
            contents: bytemuck::bytes_of(&integration),
            usage: BufferUsages::UNIFORM,
        });
        let state_usage = BufferUsages::STORAGE | BufferUsages::COPY_SRC;
        let state = |label, values: &[f32]| {
            device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some(label),
                contents: bytemuck::cast_slice(values),
                usage: state_usage,
            })
        };
        let position = state("modena resident positions", &positions);
        let velocity = state("modena resident velocities", &velocities);
        let force = buffer(device, "modena resident force", 3 * n, state_usage);
        let aux = buffer(device, "modena resident auxiliaries", 2 * n, state_usage);
        let staging = buffer(
            device,
            "modena resident staging",
            11 * n,
            BufferUsages::COPY_DST | BufferUsages::MAP_READ,
        );
        let pair_group = bind_group(
            device,
            &model.pipeline.get_bind_group_layout(0),
            [&model.uniform, &position, &force, &aux],
        );
        let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("modena resident Verlet layout"),
            entries: &[
                wgpu::BindGroupLayoutEntry {
                    binding: 0,
                    visibility: wgpu::ShaderStages::COMPUTE,
                    ty: wgpu::BindingType::Buffer {
                        ty: wgpu::BufferBindingType::Uniform,
                        has_dynamic_offset: false,
                        min_binding_size: None,
                    },
                    count: None,
                },
                storage_entry(1, true),
                storage_entry(2, true),
                storage_entry(3, false),
            ],
        });
        let verlet_group = bind_group(device, &layout, [&uniform, &position, &velocity, &force]);
        let pipeline_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("modena resident Verlet pipeline layout"),
            bind_group_layouts: &[Some(&layout)],
            immediate_size: 0,
        });
        let module = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("modena resident Verlet"),
            source: wgpu::ShaderSource::Wgsl(VERLET.into()),
        });
        let pipeline = |entry| {
            device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                label: Some(entry),
                layout: Some(&pipeline_layout),
                module: &module,
                entry_point: Some(entry),
                compilation_options: Default::default(),
                cache: None,
            })
        };
        let kick_drift = pipeline("kick_drift");
        let kick = pipeline("kick");
        let energy_history = EnergyHistory::new(device, &uniform, &velocity, &aux, &position);
        let mut first = device.create_command_encoder(&Default::default());
        dispatch(&mut first, &model.pipeline, &pair_group, n);
        model.queue.submit([first.finish()]);
        let initial_bytes = (6 * n * size_of::<f32>()
            + 2 * size_of::<GpuParams>()
            + size_of::<IntegratorParams>()) as u64;
        Ok(Some(Self {
            model,
            n,
            mass: mass.into(),
            step: 0,
            position,
            velocity,
            force,
            aux,
            staging,
            pair_group,
            verlet_group,
            kick_drift,
            kick,
            energy_history,
            transfers: ResidentTransfers {
                uploaded_bytes: initial_bytes,
                readback_bytes: 0,
                compute_submissions: 1,
            },
        }))
    }

    pub fn step(&self) -> usize {
        self.step
    }

    pub fn transfers(&self) -> ResidentTransfers {
        self.transfers
    }

    /// Submit complete velocity-Verlet steps without host state transfer.
    pub fn advance(&mut self, steps: usize) -> Result<()> {
        let last = self.next_step(steps)?;
        while self.step < last {
            let batch = (last - self.step).min(STEPS_PER_SUBMISSION);
            let mut encoder = self
                .model
                .device
                .create_command_encoder(&Default::default());
            for _ in 0..batch {
                self.encode_step(&mut encoder);
            }
            self.submit_compute(encoder, batch);
        }
        Ok(())
    }

    /// Advance and return one energy record after the closing kick of each step.
    ///
    /// Records are returned in physical step order and contain three mapped
    /// f32 values apiece. On a readback error, the step counter still includes
    /// the submitted batch.
    pub fn advance_with_energy(&mut self, steps: usize) -> Result<Vec<ResidentEnergy>> {
        let last = self.next_step(steps)?;
        let mut records = Vec::new();
        records
            .try_reserve_exact(steps)
            .map_err(|error| invalid(&format!("energy history allocation failed: {error}")))?;
        while self.step < last {
            let batch = (last - self.step).min(STEPS_PER_SUBMISSION);
            let mut encoder = self
                .model
                .device
                .create_command_encoder(&Default::default());
            self.energy_history.reset(&mut encoder);
            for _ in 0..batch {
                self.encode_step(&mut encoder);
                self.energy_history.record(&mut encoder);
            }
            self.submit_energy_records(encoder, batch, batch, |energy| records.push(energy))?;
        }
        Ok(records)
    }

    /// Reduce and map the current step's energy without advancing the trajectory.
    ///
    /// This submits one compute pass and maps three f32 values.
    pub fn observe_energy(&mut self) -> Result<ResidentEnergy> {
        let mut encoder = self
            .model
            .device
            .create_command_encoder(&Default::default());
        self.energy_history.reset(&mut encoder);
        self.energy_history.record(&mut encoder);
        let mut current = None;
        self.submit_energy_records(encoder, 0, 1, |energy| current = Some(energy))?;
        current.ok_or_else(|| invalid("missing current energy record"))
    }

    fn submit_energy_records(
        &mut self,
        mut encoder: wgpu::CommandEncoder,
        steps: usize,
        record_count: usize,
        receive: impl FnMut(ResidentEnergy),
    ) -> Result<()> {
        let byte_count = self
            .energy_history
            .copy_to_staging(&mut encoder, record_count);
        self.submit_compute(encoder, steps);
        let finite = self
            .energy_history
            .read(&self.model.device, byte_count, receive)?;
        self.transfers.readback_bytes = self.transfers.readback_bytes.saturating_add(byte_count);
        if !finite {
            return Err(invalid(&format!(
                "nonfinite state or energy in batch ending at step {}",
                self.step
            )));
        }
        Ok(())
    }

    fn next_step(&self, steps: usize) -> Result<usize> {
        self.step
            .checked_add(steps)
            .ok_or_else(|| invalid("step counter overflow"))
    }

    fn encode_step(&self, encoder: &mut wgpu::CommandEncoder) {
        dispatch(encoder, &self.kick_drift, &self.verlet_group, self.n);
        dispatch(encoder, &self.model.pipeline, &self.pair_group, self.n);
        dispatch(encoder, &self.kick, &self.verlet_group, self.n);
    }

    fn submit_compute(&mut self, encoder: wgpu::CommandEncoder, steps: usize) {
        self.model.queue.submit([encoder.finish()]);
        self.transfers.compute_submissions = self.transfers.compute_submissions.saturating_add(1);
        self.step += steps;
    }

    /// Map a complete snapshot at the requested observation boundary.
    pub fn observe(&mut self) -> Result<ResidentSnapshot> {
        let mut encoder = self
            .model
            .device
            .create_command_encoder(&Default::default());
        let atom_bytes = (self.n * size_of::<f32>()) as u64;
        for (source, offset, count) in [
            (&self.position, 0, 3),
            (&self.velocity, 3, 3),
            (&self.force, 6, 3),
            (&self.aux, 9, 2),
        ] {
            encoder.copy_buffer_to_buffer(
                source,
                0,
                &self.staging,
                offset * atom_bytes,
                count * atom_bytes,
            );
        }
        self.model.queue.submit([encoder.finish()]);
        let byte_count = 11 * atom_bytes;
        let snapshot = read_f32(&self.model.device, &self.staging, byte_count, |all| {
            if all.iter().any(|x| !x.is_finite()) {
                return None;
            }
            let n = self.n;
            let velocities = &all[3 * n..6 * n];
            Some(ResidentSnapshot {
                step: self.step,
                positions: all[..3 * n].to_vec(),
                velocities: velocities.to_vec(),
                forces: all[6 * n..9 * n].to_vec(),
                potential: all[9 * n..10 * n].iter().map(|&x| f64::from(x)).sum(),
                kinetic: velocities
                    .iter()
                    .map(|&v| f64::from(v).powi(2))
                    .sum::<f64>()
                    * (self.mass * 0.5),
                virial: all[10 * n..11 * n].iter().map(|&x| f64::from(x)).sum(),
            })
        })?;
        self.transfers.readback_bytes = self.transfers.readback_bytes.saturating_add(byte_count);
        snapshot.ok_or_else(|| invalid("nonfinite resident trajectory"))
    }
}
