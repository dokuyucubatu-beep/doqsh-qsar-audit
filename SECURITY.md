# Security policy

DoQSh is alpha software (0.3.0a10). It runs locally on files you provide and
does not send data over the network.

## What the tool does and does not do

- It does not deserialize pickles or other executable model formats. Supported
  models are read from JSON specifications and replayed with numpy.
- XGBoost models are exported to a JSON spec
  by an explicit export step; DeepChem audits only run code you pass in
  yourself. Do not run the DeepChem path on untrusted models.
- Reports are static HTML plus JSON. Input text such as molecule names is
  escaped, but treat reports built from untrusted input with the usual care.

## Reporting a vulnerability

Please report privately, not in a public issue:

1. Use GitHub private vulnerability reporting on the repository
   (Security tab, "Report a vulnerability"), or
2. contact the maintainers through their GitHub profiles.

Include the version, a minimal input that reproduces the problem and what you
expected. This is a small research project: reports are handled on a best-effort
basis, with no guaranteed response or fix times.

## Supported versions

Only the latest alpha release and the `main` branch.
