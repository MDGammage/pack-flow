---
name: flow-design
description: How to size a machine's gas path (throats and nozzles, lines, vacuum conductance, particle capture, breakdown between conductors) with pack-flow. Use when a calculation in a product that pins pack-flow chokes a gas, sizes a line or pump path, traps particles, or sets a voltage on a conductor in gas.
---

# Gas flow and vacuum, with pack-flow

The pack holds the relations. The product holds the gas properties, its standard conditions, its
requirements and its design points, each with its source.

## Rules

- **Properties are the product's.** Pass gamma, the specific gas constant, viscosity and molar mass
  in. Write them once, in a table that cites its handbook, at the temperature the calculation uses.
  Never let a function pick a gas by name.
- **Say the standard.** SLPM in a product is at one stated reference (0 °C, 1 atm, say). Convert
  with that product's own constants. The pack does not convert SLPM.
- **Choked means P0 / P above the critical ratio.** Check `p0_over_p(1, gamma)` (1.893 for a
  diatomic gas, 2.05 for a monatomic one) before using `choked_k`.
- **Name the regime.** Below about 10 Torr, a particle's mean free path is microns. A sub-micron
  particle is then deep in slip (Kn >> 1), and its relaxation time grows as 1/P. A correlation
  fitted at 1 atm, such as a cyclone's, does not carry down there. The long-tube viscous
  conductance holds only for Kn < 0.01 and laminar flow, so state both numbers next to it.
- **Breakdown is checked over the whole span.** Use `lowest_on_span` over every gap and every
  pressure the conductor sees, never at one design point. Anchor the curve at a measured minimum
  for the gas, and cite it.
- **Every number a calculation prints is printed, not typed.** A document copies it from the
  calculation's output.

## Tools

- `flow-calc choked GAMMA RS T0 D_MM P0_PA [CD]`, `flow-calc mach AREA_RATIO GAMMA [sub]`,
  `flow-calc paschen PD A B GAMMA`, `flow-calc colebrook RE EPS D`.
- Python, on `PYTHONPATH` in a seat's cycle: `flow_pack.isentropic`, `.particles`, `.lines`,
  `.paschen`.

## When the pack is wrong

Never edit the pack's checkout (it is read-only). Leave a suggestion in pack-flow's box, with the
case that fails. A product moves to a new version only by a PR that pins its tag and shows its
calculations' printed output unchanged, or explains each change.
