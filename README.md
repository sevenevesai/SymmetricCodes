# Symmetric quantum codes: lengths, symmetries and exact certificates

Mark T. Short, Independent researcher, [seveneves.ai](https://seveneves.ai).

Papers on quantum codes in the symmetric subspace of `n` qubits (permutation-invariant codes; equivalently two-mode bosonic codes of fixed photon number `n`), each with the programs and integer or interval certificates its computer-assisted statements rest on.

| Paper | Folder | Version | DOI |
|---|---|---|---|
| [A tetrahedral graph and real tori of nineteen-qubit codes](pi-nineteen-tori/README.md) | [`pi-nineteen-tori`](pi-nineteen-tori) | 1.0.0, 2026-12-14 | [10.5281/zenodo.25190829](https://doi.org/10.5281/zenodo.25190829) |
| [Rotation stabilizers and disconnected families of symmetric qubit codes](pi-rotation-types/README.md) | [`pi-rotation-types`](pi-rotation-types) | 1.0.0, 2026-12-14 | [10.5281/zenodo.25189663](https://doi.org/10.5281/zenodo.25189663) |
| [Minimum length of symmetric qubit codes at distance six and bounds at distance eight](pi-six-bound/README.md) | [`pi-six-bound`](pi-six-bound) | 1.0.0, 2026-12-14 | [10.5281/zenodo.25184729](https://doi.org/10.5281/zenodo.25184729) |
| [Time-reversal symmetric qubit codes of even distance below the conjectured minimum length](pi-time-reversal/README.md) | [`pi-time-reversal`](pi-time-reversal) | 1.0.0, 2026-12-14 | [10.5281/zenodo.25189206](https://doi.org/10.5281/zenodo.25189206) |

Each folder holds one paper (`paper/main.pdf`, LaTeX sources), the programs and data behind
it, and a README that separates what is proved by hand, what is computer-assisted with exact
or interval arithmetic, and what is numerical evidence only. A folder without a paper holds
programs and data that a paper in another folder uses.

Status: the only review of these papers is independent AI review passes; there is no human
review and no proof-assistant formalization. The mathematics, the programs and the text were
produced with AI assistance.

## Reproduce

Python 3.13 and `pip install -r requirements.txt`. Run every command from the repository root;
each paper's README lists its commands with the expected output and run time. CI runs the
commands marked there on every push.

## License

Papers are CC BY 4.0; code is MIT licensed. See [LICENSE](LICENSE).
