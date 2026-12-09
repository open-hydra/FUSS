# User Guide

How to prepare, configure, run and restart a FUSS case. If you are new to FUSS, start from
[Getting Started](../getting-started/index.md).

<div class="grid cards" markdown>

-   :material-folder-outline:{ .lg .middle } __Prepare a Case__

    ---

    The case directory and the mesh, the materials, the initial field and the heat source, the boundary conditions.

    [:octicons-arrow-right-24: Case directory](case-directory.md) · [Materials](materials.md) ·
    [Initial conditions](initial-conditions.md) · [Boundary conditions](boundary-conditions.md)

-   :material-tune:{ .lg .middle } __Configure__

    ---

    `input.ini`: its syntax and sections, what can change during a run, the output files and probes.

    [:octicons-arrow-right-24: Input file](input.md) · [Runtime changes](configure/runtime-changes.md) ·
    [Output and probes](configure/output.md)

-   :material-play-circle-outline:{ .lg .middle } __Run__

    ---

    Launching the solver and its exit codes, OpenMP and MPI, the log, restarting a run.

    [:octicons-arrow-right-24: Run a case](run-a-case.md) · [Parallel execution](parallel.md) · [The log](log.md) ·
    [Restart](restart.md)

-   :material-speedometer:{ .lg .middle } __Advanced Setup__

    ---

    Multigrid: grid sequencing and FAS cycles, the keys, their guards, and which settings to choose.

    [:octicons-arrow-right-24: Multigrid and FAS](advanced/multigrid.md)

-   :material-book-open-variant:{ .lg .middle } __Reference__

    ---

    Every key of `input.ini`, and the records of `bc.txt`.

    [:octicons-arrow-right-24: Parameter registry](reference/registry.md) ·
    [Boundary-condition records](reference/boundary-conditions.md)

</div>
