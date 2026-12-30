# The renormalised source of gravitons on the Schwarzschild metric and the loss of mass at second order

**Arhan Canli** (Quantavane). Preprint, version 1.0, 31 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
A black hole should radiate gravitational waves, as it radiates light. D. N. Page computed the power in 1976: λ₂/M² with λ₂ ≈ 3.84·10⁻⁶ (Planck units, no rotation). One then says that the mass falls at this rate. But gravitational waves are perturbations of the metric itself. They have no local energy density on which all observers agree, and their local quantum theory needs auxiliary fields, the ghosts. In perturbation theory around a fixed Schwarzschild metric the mean metric of second order obeys

    G₁[⟨k⟩] = 8π T ,

where T is the renormalised mean of the quadratic part of the quantum equation of motion, ghosts included. Does such a source exist for a hole that radiates into empty space? Is it conserved and regular at the horizon? Does it make the mass fall at Page's rate, whatever the gauge and the subtraction?

## What was known
The number and the physical picture are not ours: D. N. Page (1976; 2013, arXiv:1301.4995). B. Allen, A. Folacci and A. C. Ottewill (1988) gave the renormalised effective stress tensor of gravitons on vacuum space-times; we know this paper only by its abstract and through others. The abstract of a later paper of B. Allen and A. C. Ottewill (1992) says that the renormalised tensor does not depend on the gauge parameter. We prove this only for the flux, our formulas suggest that the local values do change, and we could not resolve this without the text (Section 1.6 of the paper). S. Hollands and R. M. Wald (arXiv:1201.0463) found the identity between the second order Einstein tensor and the symplectic current. E. Bianchi and D. E. Paraizo (arXiv:2603.13120) wrote down the balance law at null infinity with the gravitational waves. L. R. W. Abramo and F. Finelli (arXiv:gr-qc/9907102) studied the second order equation for classical waves. The idea that fluctuations of the metric drive the change of a hole goes back to P. Candelas and D. W. Sciama (1977) and J. W. York (1983). D. Häfner and C. K. M. Klein (arXiv:2602.09796) constructed Unruh's state for the Weyl scalars of rotating holes.

## Result
**Theorem.** Around the Schwarzschild metric of mass M:

- **There is a source.** We construct static two-point functions of the metric perturbation and of the ghosts that satisfy the gauge identities exactly and are Unruh's state for all gauge-invariant observables outside the hole. The source formed with them is conserved, static, spherically symmetric, and smooth across the future horizon. It has no free constant if no length is allowed in the subtraction.
- **The flux is Page's.** 4πr² T_v^r = −λ₂/M² at every radius and on the horizon. The same number results from every other static representation of this state, for every linear covariant gauge outside the hole, and for every local subtraction that has no preferred direction of time.
- **The mass function falls at this rate.** The spherically symmetric solutions of the second order equation have m(v,r) = m₀ − λ₂ v/M² + a(r).

**Why the subtraction does not matter.** It is local and made from the metric alone, so it does not know a direction of time. The energy flux changes sign when time is reflected. So the flux is one half of the classical flux of the difference between the state and its mirror image. In this difference nothing is infinite, and the ghosts cancel.

## What is not shown
- **This is not full quantum gravity.** General relativity is used as an effective theory, to second order, around one fixed Schwarzschild metric.
- **Nothing about long times.** The correction grows linearly in time and can be trusted only as long as the mass has hardly changed. Higher orders and the end of the process are not treated.
- **No collapse.** The hole is there from the beginning.
- **The local values of the source depend on the gauge.** Only the flux, and with it the rate, does not. The static functions a(r) and p(r) in the second order metric are not computed.
- Unruh's pair is given in the harmonic gauge only near each radius, on collars that include the horizon. Whether it exists in this gauge on the whole outside is open. A positive state for the whole region across the horizon is not constructed either.
- Quoted, not proved: the reduction of the linearised equations to one wave equation for each partial wave (Regge, Wheeler, Zerilli, Moncrief), standard facts on Hadamard's parametrix and wave front sets, two identities for the action of general relativity (Iyer, Hollands, Wald), and Bondi's law in the remark on null infinity.

## How it works
Outside the hole the two-point functions come from a filter in frequency that is applied to the commutator functions. It commutes with every static operator, so all gauge identities stay exact. At the horizon we use the Riemannian (imaginary time) Schwarzschild manifold, on which the horizon is a smooth sphere. The Green functions exist there although there is a negative direction (Gross, Perry, Yaffe) and there are three zero modes, the displacements of the hole. Continued to real time they give the state of Hartle and Hawking after two constants are removed, which belong to fluctuations of the mass and of the angular momentum. Unruh's state differs from it by a smooth function.

## Relation to our other preprints
For a scalar field ([quantavane-slow-evaporation-flat](https://github.com/arhancanli/quantavane-slow-evaporation-flat)) and for light ([quantavane-slow-evaporation-by-light](https://github.com/arhancanli/quantavane-slow-evaporation-by-light)) we constructed approximate solutions of the semiclassical Einstein equation for a time in which the mass changes by a factor. Gravitational waves were left out there. This preprint does not fill that gap, since it covers only times in which the mass hardly changes.

The search for earlier work was limited; the last section of the paper says what was looked at. We make no claim of priority.

## Program
All proofs are by hand. `programs/check_source.py` (Python 3, standard library only) repeats several calculations. In exact rational arithmetic it tests the reconstruction formulas for the metric perturbation, also at and inside the horizon, the covariance identity of second order, the flux in the second order Einstein tensor for l = 2 and 3, and the wave operator at the horizon. In floating-point arithmetic, without rigorous error bounds, it computes λ₂ = 3.83674·10⁻⁶. Page prints 0.000 003 836 and estimates his accuracy as about four or five digits; the relative difference is 1.9·10⁻⁴. Every part contains a control, that is a wrong formula that must fail.

```
cd programs
./run_and_check.sh python3 check_source.py
```

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Program: MIT (`LICENSE-CODE`).
