# Replication · Companion 167

Run isolated (`python -I`). Pure Python 3 standard library, zero external packages, zero floating-point arithmetic. Finite checks do not replace peer review of the general theorems.

```
python -I verify_origin_finite_capacity_axioms_20261213.py --out replay.json
```

Reference run (Windows Python 3.12.8): exit 0 in 0.057 s, 0 failures, 0 killgates, canonical payload SHA-256 `b1226d138fc48a8e2048be369f9d726e2ded97655bb832fab01c75d923d5981b`. Independent second-host replay SOP is included in `REPLAY_SOP_ORIGIN_FINITE_CAPACITY_AXIOMS_V1_20261213.md`.

SHA-256 locks:

- `verify_origin_finite_capacity_axioms_20261213.py` `3315fda24f6fb749c75fbc953fed924a721900afe90b11fc37dff24896d8a7ae`
- `ORIGIN_FINITE_CAPACITY_AXIOMS_20261213_LATEST.json` `243633b368764e1073ec2141322554bb070c34d562ed69f1020fa8528e022d6c`
- `REPLAY_SOP_ORIGIN_FINITE_CAPACITY_AXIOMS_V1_20261213.md` `dfc8f3cd2aced9df179ac4ea02a57132eff28b97f86d01a3b8b073ea9a46f63a`
