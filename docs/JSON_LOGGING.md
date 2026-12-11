# Diagnostic JSON logging

`icarion_main --log-format json` selects structured diagnostic records. One shared
formatter implementation serializes the four fields with jsoncpp for both console
and file sinks. Quotes, backslashes, line breaks and control characters are escaped,
so each logger record occupies one JSON Lines record. Valid UTF-8 message content
is preserved when decoded; non-ASCII characters can appear as JSON escapes.

This interface is for diagnostics, not trajectory serialization or scientific
provenance. Parse fields by name rather than relying on object-member order or the
literal spelling of escapes.

[HDF5 output](HDF5_OUTPUT_STRUCTURE.md) remains the authority for scientific data,
completion and input provenance. JSON diagnostics are not a complete collision,
reaction or trajectory event history.

## Options and destinations

| CLI option | Meaning |
| --- | --- |
| `--log-format text` | Default human-readable logger pattern. `json` selects the four-field record below. Other format names reject. |
| `--log-level INFO` | Default threshold. Accepted CLI spellings are `DEBUG`, `INFO`, `WARN`, `ERROR`. |
| `--verbose` | Sets DEBUG; parsed as an alias, not a separate diagnostic history. |
| `--log-file FILE` | Adds a rotating file sink alongside the console sink. It does not replace console output. |

The logger is initialized after argument parsing and before normal configuration
loading. Help/version and parser errors can return before initialization. Paths
passed to `--log-file` follow the process working directory when relative; they are
independent of `output.folder` and `--output-dir`. Use separate paths for the logger
file and OutputManager's optional text progress file to avoid two writers targeting
one file. `simulation.log` is not an automatically selected JSON filename.

`Logger::init` defaults to a 50 MiB rotation size and passes `max_files=3` to
spdlog's rotating sink. There is no CLI rotation-size setting. Both sinks use the
selected format and threshold. File-sink creation failure is printed to stderr;
the program continues with available console logging. Verify the file exists and
is writable rather than assuming a requested file received every message.

Category loggers flush on errors and the logger configures periodic flushing every
three seconds. Normal shutdown flushes via spdlog. Forced termination can leave
missing diagnostics. A log message is not a durability guarantee for HDF5 output.

## Record fields

A record can look like:

```json
{"time":"2026-01-01T10:30:52.704","level":"info","cat":"main","msg":"Starting simulation"}
```

This is an illustrative schema example, not a run receipt.

| Field | Type and interpretation |
| --- | --- |
| `time` | Host local calendar timestamp with milliseconds, without timezone/UTC offset. It is not simulation time. |
| `level` | spdlog severity string, such as `debug`, `info`, `warning`, `error` or `critical`. Backend severity support is wider than the accepted CLI threshold list. |
| `cat` | Logger name/category. Convenience categories include main, config, integrator, hdf5, physics, perf, gpu and reactions; categories can be created dynamically. |
| `msg` | Formatted diagnostic text. There are no universal typed event, ion-ID, position, rate or physical-unit fields. |

Units belong to each message's text; for example the debug `Timer` logs wall duration
in ms. Do not infer units from the timestamp or parse arbitrary text as a stable
scientific schema. Profiling output selected by `--profile-output` is a different
interface. Changing `write_interval` changes trajectory sampling, not log severity.

The console stream can also contain plain help, configuration-loader output,
`ICARION_RESULT`, sink announcements and other direct stdout/stderr messages.
Redirected stdout is therefore not a pure JSON document or guaranteed JSON Lines
stream. The logger file contains serialized logger records; direct stdout/stderr messages
are separate.

## A bounded run and a failure check

From the source root, with a matching CPU build and writable destinations:

```bash
build/src/icarion_main --log-format json --log-file /tmp/icarion-diagnostic.jsonl --output-dir /tmp/icarion-log-check --set simulation.total_time_s=3e-9 examples/ims/ims_basic.json
```

This shortens the supplied example for startup/output diagnosis. It is not a mobility
measurement. Inspect process status and the HDF5 completion marker separately.
A missing input produces an error and nonzero process status:

```bash
build/src/icarion_main --log-format json --log-file /tmp/icarion-failure.jsonl /tmp/missing-icarion-config.json
```

Choose fresh paths and do not rely on an existing file with the same name being
absent. Keep both stdout and stderr. Invalid CLI options can fail before a structured diagnostic is available.

For an unrotated logger file, this strict parser reports malformed or damaged input
rather than silently skipping it:

```python
import json
from pathlib import Path

path = Path("/tmp/icarion-diagnostic.jsonl")
records = []
for line_number, line in enumerate(path.read_text().splitlines(), 1):
    try:
        records.append(json.loads(line))
    except json.JSONDecodeError as error:
        raise ValueError(f"{path}:{line_number}: invalid diagnostic JSON") from error
```

Further table/plot analysis can use the parsed records with pandas, but pandas is
not required for C++ logging. Sorting local timestamps does not establish a causal
thread order or a complete event timeline. Inspect rotated files as well when the
size limit has been reached.

## Concurrency and interpretation

Console/file sinks use spdlog's multithreaded sink classes. The category registry in
`Logger::get` is a separate static unordered_map with no registry lock; concurrent
first creation/reinitialization is not certified by the sink choice. Do not claim
universal logger thread safety from the `_mt` sinks. Normal initialization must
precede logging, and diagnostics remain distinct from deterministic numerical state.

For a failure report retain the raw line, command, source/executable identity,
configuration and surrounding stderr. Validate JSON strictly. Keep scientific
records and completion checks in HDF5; a clean-looking log cannot replace them.
See [CLI usage](CLI_USAGE.md) and [troubleshooting](TROUBLESHOOTING.md).
