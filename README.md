## Troubleshooting dose optimization

The optimizer evaluates the equilibrium residual at the safety target temperature
`T_work - ΔT`; it does not infer safety from the absence of a temperature root.
If Kihara/Langmuir parameters are missing for a guest present in the gas, the
program now stops with an explicit input error rather than reporting a misleading
"dose not found" or a false zero dose. The default configuration intentionally
contains no guessed Langmuir parameters, so it cannot produce a physically
meaningful dose until these parameters are supplied and validated.
