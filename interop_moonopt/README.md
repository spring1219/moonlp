# Moonopt model adapter

Import `spring1219/moonlp_interop/adapter` and call `@adapter.from_moonopt(model)` to obtain a moonlp model. From the source workspace run `moon run interop_moonopt` for the production, portfolio and unit commitment examples.

The in-memory adapter maps moonopt's infinity sentinel (`1e30`) and preserves finite bounds below it. For text handoff, use `@adapter.write_mps_checked(model)`. It reports an error for finite upper bounds in [1e29, 1e30) and finite lower bounds in (−1e30, −1e29], which the upstream 0.6.0 writer would omit.
