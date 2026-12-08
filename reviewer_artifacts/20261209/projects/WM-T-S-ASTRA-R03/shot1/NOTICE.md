This project migrates the assigned scientific implementation by Daniel Cordier, including its numerical constants, source database slice and heat-capacity tables.

Scientific attribution:
- Gross, J.; Sadowski, G. (2001), Perturbed-Chain SAFT: An Equation of State Based on a Perturbation Theory for Chain Molecules, Industrial & Engineering Chemistry Research 40, 1244–1260, DOI 10.1021/ie0003887.
- Cordier, D. et al. (2021), Vertical compositional variations of liquid hydrocarbons in Titan's alkanofers, supplied manuscript.
- The upstream program requests citation of Cordier et al. (2021) or Cordier et al. (2017), Nature Astronomy 1, 0102, DOI 10.1038/s41550-017-0102.
- Source solid-heat-capacity comments attribute benzene to Oliver et al. (1948), acetonitrile to Putnam et al. (1965), and HCN to Giauque and Ruehrwein. Butane's table has no explicit bibliographic attribution in the supplied routine.
- Joback group coefficients and their original signs are preserved from the supplied source; no claim is made to have independently verified the cited external tables.

The supplied FOUL library states copyright 2010–2011 Philipp Emanuel Weidmann and GPL version 3. Its presentation, formatting and timing implementation is not included or translated here.

The packet did not include a separate license for the scientific Fortran implementation. This notice does not assert a new upstream license or erase attribution.

Frozen delivery note: submission.toml identifies src/TitanPCSAFT.jl and the three common interfaces. Analytical self-checks and intentional corrections, including the entropy reference-state repair, are documented in docs/SCIENTIFIC_NOTES.md. Compilation and execution were unavailable during generation and repair.