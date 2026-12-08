Scientific and implementation provenance:

- Joachim Gross and Gabriele Sadowski, “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI 10.1021/ie0003887. The EOS expressions and universal coefficients follow the supplied paper.
- Daniel Cordier's supplied PC-SAFT Titan Fortran 2008 implementation, 2013–2021, provided the migration reference, examples, and explanations of printed equation corrections.
- Cordier, Bonhommeau, Vu, Choukroun, and García-Sánchez, “Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers” (2021), supplied the Titan scientific context and parameter conventions.
- Public validation rows are the supplied frozen EgiChem reference captures dated 2026-08-21. They occur only in tests.

The Julia project implements the non-associating equation directly. It does not embed or call the original Fortran implementation, its FOUL output library, an external thermodynamic engine, or a table of computed states.