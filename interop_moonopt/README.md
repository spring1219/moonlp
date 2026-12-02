# Moonopt model adapter

The local distribution pairs adapter `0.1.4` with `spring1219/moonlp@1.2.3` and upstream `Freon793/moonopt@0.6.0`.

Import `spring1219/moonlp_interop/adapter` and call `@adapter.from_moonopt(model)` to obtain a moonlp model. From the source workspace run `moon run interop_moonopt` for the production, portfolio and unit commitment examples.

Use [the ZIP consumer check](../README.md#分发包与库外消费) to reproduce the in-memory conversion, MPS round trip and SOCP extension with the separately packaged adapter.

The in-memory adapter maps moonopt's infinity sentinel (`1e30`) and preserves finite bounds below it. For text handoff, use `@adapter.write_mps_checked(model)`. It reports an error for finite upper bounds in [1e29, 1e30) and finite lower bounds in (−1e30, −1e29], which the upstream 0.6.0 writer would omit.

Use unique variable names with the upstream MPS writer. To have MoonLP check for duplicate names, convert the model with `@adapter.from_moonopt(model)` and call `to_mps_string_checked()` on the converted model.
