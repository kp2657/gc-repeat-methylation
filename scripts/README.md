# scripts/

Stage scripts live here. Import the Workbench scripts one at a time, each with a test or a
small checkable output, rather than in bulk.

To import from the Workbench folder (74-77, 80p/q/r, 97-104, 103b):
- Copy code only. Never copy anything from `results/`.
- Do not import script 103 (invalid). Use 103b.
- Record the source filename and date in the script header.
- Parameters (N, OUTN, WORKERS, SHARD, NSH) should move into `config/` or CLI arguments.
