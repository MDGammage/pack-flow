# pack-flow

A jig pack (framework, packs and products design D1, D5 and D6). It holds the relations used to size a machine's gas path: the choked throat and the nozzle, particles in a rarefied gas, pipe friction and vacuum-line conductance, and gas breakdown between conductors. It comes with the skill that says how to use them and the tests that hold them.

- `python/flow_pack/`:
  - `isentropic`: `choked_k` (the sonic mass flux per pascal and m2), `area`, `area_ratio`, `mach_from_area_ratio`, `p0_over_p` and `t0_over_t`;
  - `particles`: the kinetic-theory `mean_free_path`, `knudsen`, the Cunningham slip correction, the Stokes `relaxation_time`, and `diameter_for`, which inverts it;
  - `lines`: Colebrook-White friction, `reynolds`, the long-tube viscous conductance, and conductances in `series`;
  - `paschen`: the Townsend form, its minimum, the curve anchored at a measured minimum, and the lowest breakdown voltage over a span of pd.
- `bin/flow-calc`: the same from a shell.
- `skills/flow-design/SKILL.md`: the rules, for the seats.
- `tests/`: run with `python3 -m unittest discover -s tests -t .`.
  - `tests/reference/mcs_flow.py` holds verbatim excerpts of the MCS v2 functions the pack came from (code only; the commit is in `SOURCE_COMMIT`). Each function is held to its excerpt on random cases, equal to the last bit.
  - Each function is also checked against a textbook point.

Numbers in, numbers out. The pack holds no gas table and no unit convention. A product keeps its own: the properties it chose with their sources, its standard conditions for SLPM, its requirements and its design points. It passes the properties in.

Where it came from: MCS v2's `analysis/nozzle_gas_dynamics.py`, `vacuum_sizing.py`, `capture_foreline_vent.py`, `cyclone_array.py`, `n2_line_sizing.py` and `paschen_conductors.py`.

A product pins it in `.jig/config.toml`:

```toml
[packs]
flow = "v0.1.0"
```

Versions are tags `vX.Y.Z`. A tag is never moved.
