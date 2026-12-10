# Technical reference

This reference describes the development branch of PlantVirome (0.1.3.dev0). Stable 0.1.2 differs in global version flags and dependency declarations. Always record the installed version and source revision.

| Reference | Purpose |
|---|---|
| [CLI](cli.md) | Arguments, flags and defaults |
| [YAML parameters](parameters.md) | Schema and nested configuration |
| [Configuration examples](configuration-examples.md) | Reusable starting points |
| [Output formats](output-formats.md) | Files, columns and coordinate conventions |
| [Algorithms](algorithms.md) | Implementation map |
| [Dependencies](dependencies.md) | Python and external tools |
| [Exit status](exit-status.md) | Failure, completion and reruns |

Start with the [User Guide](../user-guide/overview.md) for workflows and the [Scientific Pipeline](../pipeline/overview.md) for interpretation. The generated CLI and YAML reference pages can be refreshed with `python scripts/generate_reference.py .` from the source checkout. They describe the declared interface, not a guarantee of successful runtime execution.
