# Manifests

`paper_outputs.sha256` is the reference checksum file for publication artifacts.

Notes:

- You should only create this file after a canonical full-scale run.
- It is normal for this file to be absent before that point.
- Do not delete it once committed; rerun verification depends on it.

Generate it after one canonical full-scale run:

```bash
./scripts/verify_paper_outputs.sh --write-reference
```

Then commit `manifests/paper_outputs.sha256` so future reruns can verify exact matches:

```bash
./scripts/verify_paper_outputs.sh
```
