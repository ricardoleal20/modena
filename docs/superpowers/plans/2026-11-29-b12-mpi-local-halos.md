# B12 MPI implementation sequence

1. Use typed integer forward identities and floating-point coordinates. Reproduce the old failure on real MPI, then pass force and energy checks on 2 and 4 ranks, including large IDs and empty ranks.
2. Add a persistent halo workspace to the MPI pair path. Validate the radius for the grid. Filter per peer using periodic subdomain distance, reuse position/force and neighbor buffers when possible, record bytes and rebuilds, and test reverse-force routing against the serial provider at faces and corners.
3. Add a rank-local velocity Verlet driver with typed destination migration and scalar diagnostics. Run no replicated mechanical-state gather inside the step. Validate actual crossings and empty ranks against the serial trajectory.
4. Run the local strong and weak scaling cases on real 2 and 4 ranks, report the measured bytes and timing, and ship the reviewed domain.
