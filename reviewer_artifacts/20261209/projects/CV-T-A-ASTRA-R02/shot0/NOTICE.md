Scientific and migration provenance:

- Daniel Cordier, PC-SAFT-Titan Fortran 2008 implementation, supplied source and documentation, 2013–2021.
- Joachim Gross and Gabriele Sadowski, “Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules,” Industrial & Engineering Chemistry Research 40 (2001), 1244–1260, DOI: 10.1021/ie0003887.
- Cordier et al., “Vertical compositional variations of liquid hydrocarbons in Titan’s alkanofers,” supplied 2021 manuscript, arXiv:2107.06348.
- Frozen public EgiChem state table and disclosed fugacity/bubble references supplied with the task; retained exclusively as test expectations.

The implementation follows the supplied non-associating thermodynamic equations and uses the original universal model coefficients. It does not incorporate the FOUL console library or depend on the legacy Fortran runtime or databases.