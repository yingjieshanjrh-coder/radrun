# radrun

Thermal-runaway limits of radiatively cooled multilayers under intense
illumination, with laser sails as the main case and space laser optics and
solar sails as further examples.

The question is whether a stack of "extreme" materials, each one best at a
single job (high index, low loss, strong mid-IR emission, high in-plane
conductivity), can beat a single compromise material once thermal runaway is
taken into account. The code combines transfer-matrix optics,
temperature-dependent absorption and radiative balance. Every result in
`figures/output` is produced by the scripts in `figures/`.

## Main results

1. **Share-weighted runaway criterion.** A film that sheds heat only by
   radiation runs away at the temperature where
   `chi_A = 4 + chi_eps`, with `chi_A = sum_i s_i chi_i`. Here `s_i` is
   layer *i*'s share of the absorbed power, set by the standing-wave weights
   `Gamma_i = n_i <|E/E0|^2>_i`, and `chi_i = dln(alpha_i)/dlnT`. The
   runaway temperature does not depend on intensity (Fig. 1;
   `docs/derivation.md`).
2. **Logarithmic law.** For a temperature-flat absorption floor plus one
   thermally activated absorber, Eq. (6) is exact and
   `T_c ≈ Theta / ln[(A_a/A_f) Theta/(m T_c)]`. Si-containing stacks over
   three absorption floors and arbitrary Si thickness and position all
   collapse onto this curve (Fig. 2). Runaway starts once the activated
   layer carries about `m T_c/Theta` ≈ 20 % of the absorption.
3. **Placing Si in the standing wave buys little.** Moving Si to a field
   node raises `T_c` only logarithmically (457 → 501 K here) and removes
   the reflectance the Si was there to provide. The best `I_c` sits between
   the node and the antinode (Fig. 3).
4. **Hotspots.** Eq. (10) gives the sheet conductance needed to survive an
   absorbing dust grain. It scales as `a^2 ln(L/a)` and agrees with
   transient simulations to within a constant factor of about 1.8 (it is on
   the safe side). Grains larger than about 1 µm need a spreader. hBN,
   diamond and BAs cost 1–3 % in mass. Graphene is excluded by its 2.3 %
   absorption per layer (Fig. 4).
5. **Hybrid vs. single material.** With thicknesses optimised for the
   distance to reach 0.2c (1 g payload, 10 m², 100 GW beam cap, first
   runaway as the constraint), the partitioned stack hBN/SiN/Si/SiN beats
   the best single-material sail by 1.4–2.2× over absorption floors
   1e-4 to 1e-1 cm⁻¹ (Fig. 6). Control stacks show where the gain comes
   from. At 1e-2 cm⁻¹, replacing SiO2 by SiN as Si's partner shortens D by
   37 %, cladding the lit face adds 16 %, and a few nm of hBN add about 4 %.
   With weakly temperature-sensitive films (T* = 800 K) the best stack is
   the Si-free hBN/TiO2/SiN (Fig. S2).
6. **Other radiatively cooled optics.** Metals obey `chi_A <= 1/2`
   (Hagen–Rubens), so a metal reflector cannot run away and is limited only
   by its maximum temperature. In quarter-wave mirrors `I_c` grows with pair
   number because the field decays into the stack while emission keeps
   increasing. A Si high-index layer stays below TiO2 at every pair number
   (Fig. 5).

## Layout

```
radrun/materials.py     optical constants, absorption models (sources in docstring)
radrun/optics.py        transfer matrix, uniaxial layers, fields, hemispherical absorptance
radrun/thermal.py       Planck integrals, runaway point, closed forms
radrun/stack.py         free-standing stack: weights, absorptance, emissivity, I_c
radrun/sail.py          relativistic acceleration distance over the Doppler band
radrun/design.py        differential-evolution thickness optimisation
radrun/hotspot.py       axisymmetric transient hotspot model and G_min
radrun/applications.py  relay mirrors, metal-faced solar sails
docs/derivation.md      derivations of Eqs. (1)-(11)
figures/                one script per figure; output in figures/output
tests/                  checks against analytic limits
```

## Reproduce

```
pip install -r requirements.txt
./run_all.sh            # tests, optimisation (~10 min), all figures
```

## Assumptions and limits

* Planar, laterally uniform films; no photonic-crystal patterning.
* Laser-band absorption is taken as wavelength-independent across the
  Doppler band. Wide-gap films use `alpha = alpha_f exp((T-300)/T*)`, with
  `T* = 400 K` by default and swept elsewhere. High-temperature absorption
  data for thin films are scarce, and this is the largest source of
  uncertainty.
* The Si activated absorption is calibrated to two values reported by
  Holdman et al. (2022): 4.5 cm⁻¹ at 800 K, and a value six decades lower
  at 300 K, both at 1.55 µm. Two-photon absorption uses
  β = 1.35 cm/GW.
* Infrared permittivities are taken as temperature independent. Free-carrier
  emission from hot Si is neglected, which makes the Si cooling estimates
  conservative.
* Mechanical strength, beam-riding stability and fabrication are outside
  the scope.

## Key references

* G. R. Holdman et al., Adv. Opt. Mater. 10, 2102835 (2022), thermal runaway of Si sails
* G. R. Jaffe et al., Nano Lett. 23(15) (2023), doi:10.1021/acs.nanolett.3c01069, dust and hotspots
* G. Santi et al., Commun. Mater. 3, 16 (2022), multilayer lightsails
* J. Brewer et al., Nano Lett. 22, 594 (2022), emissivity engineering
* L. Norder et al., Nat. Commun. 16, 2753 (2025), pentagonal PhC sails
* K. L. G. Parkin, Acta Astronaut. 152, 370 (2018), Starshot system model
* Optical-constant sources are listed in `radrun/materials.py`.

## License

MIT. See `CITATION.cff` for citation.
