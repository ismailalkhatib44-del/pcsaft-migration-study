The two DATABASE_PCSAFT files are the supplied source fixture, retained verbatim. Only those rows define named EOS inputs.

The protocol CSVs and expected_results.csv retain the supplied public material. Snapshot image filenames are provenance labels; those snapshots were not supplied as files. Reference tables do not participate in computation.

gross2001_table2.csv preserves the 78 printed pure-component parameter rows and their experimental fitting temperature ranges from Gross and Sadowski (2001), Table 2. Ranges describe data used for regression, not a guarantee of model validity or an enforced EOS cutoff. Published masses differ slightly from protocol masses and are not substituted. Published nitrogen parameters differ substantially from the Titan fixture.

gross2001_binary_fits.csv preserves the PC-SAFT fitted kij values and experimental temperature ranges from Table 4. The printed nitrogen-ethylene range is reversed; the archived Tmin/Tmax columns put its endpoints in increasing order. These are optimized fits within the paper's study, not the protocol's zero-kij predictive convention. They are never injected into named-source calculations.

The paper's Table 2/4 fit deviations, alternate-SAFT/PR comparison columns, figure coordinates and experimental bibliography are not computational correlations and are not reproduced as numeric regression datasets. No experimental measurement arrays are fabricated from figures.

The source's four solid-Cp tables, all active ideal-Cp coefficients, universal constants, and Appendix B correlation coefficients are retained in src/Correlations.jl and src/TitanPCSAFT.jl, with documented units and scope.

The supplied Titan paper's ethane parameters are m=1.6114, sigma=3.5245 angstrom, epsilon/kB=190.9926 K, molar mass 30.0690 g/mol. Its quoted pair interactions are ethane-nitrogen=0.07, ethane-methane=0 and nitrogen-methane=0.03. These contextual values are recorded here without silently extending the source database.

Other contextual paper values are not executable models: Titan gravity=1.352 m/s2; representative porosity=0.05; surface T=90 K and P=1.5 bar; representative thermal gradient=0.6 K/km. The paper reports molecular diffusion coefficients at 90 K,1.5 bar of 2.58±0.10 and 1.06±0.05 in units 1e-9 m2/s for 20% N2 or ethane in methane, respectively; at 95 K,120 bar these are 2.81±0.04 and 1.14±0.02. These results do not define an interpolation or transport correlation.