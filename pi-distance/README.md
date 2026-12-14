# Code records used by the controls

Records of symmetric qubit codes that
[`pi-six-bound/controls.py`](../pi-six-bound/README.md) reads for its checks at lengths 4, 7,
13 and 19. `centres.txt` holds one record for each distance from 2 to 40, and `verify.py` is
the program that replays them in integer arithmetic.

The paper that `verify.py` refers to is not part of this release. The controls are floating
point checks of the lifted tests; no statement of the distance-six paper depends on these
records.
