# Input File Basics

FUSS reads its settings from `input.ini` in the directory it runs in, with the FiNeR parser.

- With MPI, rank 0 alone reads the file and passes its text to every rank, at set-up and at every reading during the run. Every rank takes the same values.
- A file that cannot be opened, is empty or has no section stops every rank with exit code 1.

## Syntax

```ini
[FUSS-Parameters]
res-threshold = 1e-8

[FUSS-Numerics]
time-scheme = RK3
vnn = 1.0               ; inline comment after a value
time-accurate = false
integration-variables = cons
irs-beta = 0.5
```

- A section starts with `[name]`; each option is `key = value`.
- Lines starting with `!`, `;` or `#` are comments, and `;` starts an inline comment after a value.
- A comment line may contain `=`.
- A `key = value` line that cannot be read (after a malformed section header, or with no value) is reported at set-up with its line number, for example `[WARNING] input.ini, line 7: key of [section] is not read ...`. The parameter keeps its default.

---

## Sections Read by FUSS

| Section | Content | Keys |
|---------|---------|------|
| `[FUSS-Parameters]` | New run or restart, stop criteria | [registry](reference/registry.md#fuss-parameters) |
| `[FUSS-Numerics]` | Time scheme, VNN, IRS, integration variables | [registry](reference/registry.md#fuss-numerics) |
| `[FUSS-Multigrid]` | Grid levels and iterations per level | [registry](reference/registry.md#fuss-multigrid) |
| `[FUSS-IO]` | Formats and frequencies of the output | [registry](reference/registry.md#fuss-io) |
| `[FUSS-Probes]` and one section per probe | Probes | [registry](reference/registry.md#fuss-probes), [Output and Probes](configure/output.md#probes) |

The [Parameter Registry](reference/registry.md) lists every key with its default and allowed values. It is generated from the source by `bin/DocGen` (`src/app/docgen.f90`): do not edit it by hand. Keys that come in numbered series appear there once as examples: `probe<n>` with its section (`probe-placeholder`), and `level<m>-iter` for two levels.

One key is not in the registry: `levels` in `[FUSS-Multigrid]`, the number of grid levels (default 1, no multigrid). FUSS reads it before building the registry, to know how many `level<m>-iter` keys to expect. Multigrid is set up as described in [Multigrid and FAS](advanced/multigrid.md).

The other sections of the test-case files are not read by FUSS; they are the input of the pre-processors that write `INPUT/`:

| Section | Pre-processor | Described in |
|---------|---------------|--------------|
| `[GRIB-meshgen]`, `[GRIB-Block<n>]` | GRIB (mesh) | [The Case Directory](case-directory.md#mesh) |
| `[GPB-Phase1]` | ATLAS GPB (`phase.txt`, `properties.dat`) | [Materials](materials.md) |
| `[ICB-Block<n>]` | ATLAS ICB (`ic.tec`) | [Initial Conditions](initial-conditions.md#initial-field-inputic) |
| `[STB-Block<n>]` | ATLAS STB (`st.tec`) | [Initial Conditions](initial-conditions.md#heat-source-inputst) |
| `[ATLAS-Parameters]`, `[BCB-Block<n>]`, named BC sections | ATLAS BCB (`bc.txt`) | [Boundary Conditions](boundary-conditions.md#atlas-input) |

---

## Defaults and Validation

- A key that is not set takes its default, except `time-accurate`, which is required: without it the run stops at set-up.
- FUSS looks up only the keys it knows: a misspelled key or section is ignored without a message, and the default is used. Check the spelling against the [registry](reference/registry.md).
- Every rule of the registry is checked at set-up: bounds and intervals on numbers (on each value of a list), the allowed names of a text, `true` or `false` for a logical. A value out of its rule stops the run with `[ERROR] <key> must be ...` and exit code 1.
- Text values are case-sensitive: `time-scheme = rk3` is rejected.
- A value that does not read as the type of its key stops the run, naming the file, section, key and value. Examples: `sol-diter = 2.5` or `1e4` (an integer is a plain digit string), `sol-overwrite = yes`, `vnn = abc`, a list with too many values, `vnn = NaN` or `1e999`.
- Probes must be numbered without gaps: `probe3` without `probe2` stops the run.
- IRS is switched on by `irs-beta > 0`.
- With more than one multigrid level each level stops at its `level<m>-iter`; the finest level runs to `iter-threshold` when `level1-iter` is left out (or 0). A run that sets both `level1-iter` and `iter-threshold` gets a `WARNING` line under `Input file OK`: `iter-threshold` has no effect.
