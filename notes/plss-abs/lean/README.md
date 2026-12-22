# Lean 4 check of "PLSS is a scaled ABS method"

`PlssAbs.lean` defines the two iterations independently (scaled ABS with explicit Abaffian
update; PLSS closed formula with the sketched Gram matrix) and proves that their iterates
coincide, over any field, for any sketch rule, with symmetric `W`, as long as the Gram matrices
are nonsingular (theorem `plss_eq_abs`).

## Run it
Install Lean with [elan](https://lean-lang.org/install/), then in this folder:

```
lake update            # downloads Mathlib and its prebuilt cache (a few GB)
lake build
```

The build prints the axioms used by the theorem. They must be only `propext`,
`Classical.choice`, `Quot.sound` (Lean's standard ones). `sorryAx` would mean a hole in the proof.

## What is and is not verified
- Verified: the equality of the iterates (Theorem 2 of the note). The Lean proof takes a
  slightly different route from the note (no bordered inverse) and does not need `W` to be
  nonsingular.
- To be checked by a human: that the definitions in sections 1 and 2 of the file faithfully
  transcribe the ABS and PLSS papers.
- Not covered: Corollaries 3-4 and anything about floating point arithmetic.
