The two files in DATABASE_PCSAFT retain the supplied active Titan database slice verbatim. The two parameter CSVs and two public test/reference CSVs here retain the supplied protocol data. Public reference screenshot filenames are provenance labels; screenshot files were not supplied and are not fabricated.

`gross_table2_parameters.csv` transcribes the 78 nonassociating component parameter rows in Gross and Sadowski (2001), pp.1248–1249. Temperature intervals describe the fitted experimental data, not a rigorous EOS validity boundary. The source paper's masses are retained, including its 1-hexene value of 84.616 g/mol; no silent correction is applied. Nitrogen differs from the active Titan N2 parameterization. Fit AAD columns, numbered bibliography references and comparison plots are not numerical inputs to this migration and are not reproduced here.

`gross_table4_kij.csv` retains all 24 sets of fitted interaction parameters and printed temperature ranges from p.1253. SAFT and PR columns are reference-only: these are different models, not alternative PC-SAFT fits. The nitrogen–ethylene range is retained as printed, without interpreting its descending endpoints. The paper's additional prose reports PC-SAFT kij=0.128 for CO2–decane, 0.13 for CO2–cyclohexane, 0.095 for CO2–ethane, and 0.017 for 1-chlorobutane–hexane. Polyethylene–pentane is -0.019 in the prose and -0.0195 in the figure caption; this discrepancy is not resolved by silently choosing a value.

Appendix B's coefficients are implemented verbatim in `paper_alkane_parameters`. The quoted infinite-mass limits are sigma=4.072 Å, m/M=0.02434 mol/g, epsilon/k=269.67 K. That paper correlation is an explicit alternative to fitted per-species parameters.

Cordier (2021), p.4, supplies the separately selectable ternary dataset. The study uses 90 K, surface pressure 1.5 bar, 5% porosity, Titan gravity 1.352 m/s² and representative geothermal gradient 0.6 K/km. Its diffusion and crust parameters are context rather than EOS parameters. For preservation of the reported numerical comparisons, its molecular diffusion table gives, in 1e-9 m²/s:

- N2(20%)/CH4(80%): 2.58±0.10 at 90 K/1.5 bar and 2.81±0.04 at 95 K/120 bar; WC estimate 1.65 at the first state.
- C2H6(20%)/CH4(80%): 1.06±0.05 and 1.14±0.02 at those states; WC estimate 1.24 at the first state.

The paper's noble-gas vertical enrichment ratios are Ar/Kr/Xe = 1.64/11.5/119 for isothermal crust and 1.95/8.98/33.0 with a geothermal gradient. These are study outputs, not correlations or validation targets for the standalone EOS.

All 181 embedded experimental heat-capacity data pairs and active empirical/group-contribution coefficients are retained in `src/correlations.jl`. Experimental transport trajectories, notebook plots, and digitized paper curves were not part of the packet. No tables in this directory are read by the parameterized EOS to recognize or answer a test case.

The disclosed entropy differences identify the public reference convention as residual entropy relative to the ideal gas at the same temperature and density. `evaluate_state.Sres_J_mol_K` now reports this convention; both density- and pressure-reference entropies remain explicitly available. Reference CSV values are unchanged.