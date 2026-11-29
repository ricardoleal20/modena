use super::{bind_group, buffer, dispatch, read_f32, ResidentEnergy, STEPS_PER_SUBMISSION};
use crate::error::Result;
use wgpu::BufferUsages;

const ENERGY_COMPONENTS: usize = 3;
const CURSOR_BYTES: u64 = size_of::<u32>() as u64;

const REDUCTION: &str = r#"
struct Energy {
    kinetic: f32,
    potential: f32,
    virial: f32,
}

struct History {
    next: u32,
    records: array<Energy>,
}

@group(0) @binding(0) var<uniform> params: array<vec4<f32>, 2>;
@group(0) @binding(1) var<storage, read> velocity: array<f32>;
@group(0) @binding(2) var<storage, read> aux: array<f32>;
@group(0) @binding(3) var<storage, read_write> history: History;
var<workgroup> partial: array<vec3<f32>, 64>;

@compute @workgroup_size(64)
fn record_energy(@builtin(local_invocation_index) lane: u32) {
    let n = u32(params[0].x);
    let kinetic_scale = params[0].w;
    var sum = vec3<f32>(0.0);
    for (var atom = lane; atom < n; atom += 64u) {
        let i = 3u * atom;
        // Scale before squaring so small masses can offset large velocities.
        let v = kinetic_scale * vec3<f32>(velocity[i], velocity[i + 1u], velocity[i + 2u]);
        sum += vec3<f32>(dot(v, v), aux[atom], aux[n + atom]);
    }
    partial[lane] = sum;
    workgroupBarrier();
    for (var width = 32u; width > 0u; width /= 2u) {
        if (lane < width) {
            partial[lane] += partial[lane + width];
        }
        workgroupBarrier();
    }
    if (lane == 0u) {
        let total = partial[0u];
        history.records[history.next] = Energy(total.x, total.y, total.z);
        history.next += 1u;
    }
}
"#;

pub(super) struct EnergyHistory {
    history: wgpu::Buffer,
    staging: wgpu::Buffer,
    group: wgpu::BindGroup,
    pipeline: wgpu::ComputePipeline,
}

impl EnergyHistory {
    pub(super) fn new(
        device: &wgpu::Device,
        params: &wgpu::Buffer,
        velocity: &wgpu::Buffer,
        aux: &wgpu::Buffer,
    ) -> Self {
        let values = STEPS_PER_SUBMISSION * ENERGY_COMPONENTS;
        let history = buffer(
            device,
            "modena resident energy history",
            1 + values,
            BufferUsages::COPY_DST | BufferUsages::COPY_SRC | BufferUsages::STORAGE,
        );
        let staging = buffer(
            device,
            "modena resident energy staging",
            values,
            BufferUsages::COPY_DST | BufferUsages::MAP_READ,
        );
        let module = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("modena resident energy reduction"),
            source: wgpu::ShaderSource::Wgsl(REDUCTION.into()),
        });
        let pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some("modena resident energy reduction"),
            layout: None,
            module: &module,
            entry_point: Some("record_energy"),
            compilation_options: Default::default(),
            cache: None,
        });
        let group = bind_group(
            device,
            &pipeline.get_bind_group_layout(0),
            [params, velocity, aux, &history],
        );
        Self {
            history,
            staging,
            group,
            pipeline,
        }
    }

    pub(super) fn reset(&self, encoder: &mut wgpu::CommandEncoder) {
        encoder.clear_buffer(&self.history, 0, Some(CURSOR_BYTES));
    }

    pub(super) fn encode_step(&self, encoder: &mut wgpu::CommandEncoder) {
        // One workgroup reduces strided atom totals and advances the batch cursor.
        dispatch(encoder, &self.pipeline, &self.group, 1);
    }

    pub(super) fn copy_to_staging(&self, encoder: &mut wgpu::CommandEncoder, steps: usize) -> u64 {
        let byte_count = (steps * ENERGY_COMPONENTS * size_of::<f32>()) as u64;
        encoder.copy_buffer_to_buffer(&self.history, CURSOR_BYTES, &self.staging, 0, byte_count);
        byte_count
    }

    pub(super) fn read(
        &self,
        device: &wgpu::Device,
        byte_count: u64,
        records: &mut Vec<ResidentEnergy>,
    ) -> Result<bool> {
        read_f32(device, &self.staging, byte_count, |values| {
            if values.iter().any(|x| !x.is_finite()) {
                return false;
            }
            let (records_f32, _) = values.as_chunks::<ENERGY_COMPONENTS>();
            records.extend(records_f32.iter().map(|&[kinetic, potential, virial]| {
                ResidentEnergy {
                    kinetic: kinetic.into(),
                    potential: potential.into(),
                    virial: virial.into(),
                }
            }));
            true
        })
    }
}
