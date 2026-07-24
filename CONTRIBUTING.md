# Contributing

Most PRs here are opened by volunteers' runners on their behalf; hand-written
contributions are equally welcome. Either way:

## Requirements

1. **DCO sign-off.** Every commit needs `Signed-off-by: Name <email>`
   (`git commit -s`). You certify you have the right to contribute the code
   under Apache-2.0. No copyright assignment — you keep yours.
2. **One directory per contribution**: `<conjecture-slug>/<name>/` with a
   `manifest.json` (schema in README) and a short `README.md` documenting the
   input/output contract precisely enough that a stranger can re-run it.
3. **Deterministic, stdlib-only Python 3** (v1 constraint). No network access,
   no writes outside the working directory, no randomness without a fixed seed
   in the manifest.
4. **Small and reviewable.** A reviewer must be able to read the whole thing.
   If it needs to be big, split it into reviewable pieces.

## What review checks

- The code does what its README says, and only that.
- No network/filesystem/subprocess escapes (the sandbox enforces this too —
  review is the first gate, not the only one).
- Output format matches the manifest, and re-running is bit-identical.

## What merge means

Merged code becomes executable by other volunteers' runners, pinned to the
merge SHA. It never updates in place: a fix is a new PR and a new SHA, and
Givework tasks migrate by referencing the new pin.
