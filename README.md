# Mrs Perkins’s Quilt • 37 explicit smaller dissections

Improved dissections and gallery by [Dispher1343](https://github.com/Dispher1343).

Each of the 37 different sides listed in `improved.csv` admits a tiling using **one fewer** integer square than listed in the July 2017 archive. The side lengths of the pieces have gcd 1. Repeats are allowed. This is not a claim of optimality, priority or improvement over every subsequent publication. There is no reduction for side 2027 in this set.

Open the [gallery](https://dispher1343.github.io/mrs-perkins-quilt/) or download and open `index.html` offline. Click a diagram for the corresponding SVG or expand the exact coordinates. `coordinates.csv` and `layouts.json` use a top-left origin; y increases downward. For each row of `quilts.txt`, read the tile count, width and height, then place the given side lengths at the topmost, then leftmost empty cell, as in the original archive. The summary records the parent side of the last edit, not necessarily a complete search history.

The search treated sides of tiles as connections between horizontal or vertical levels. Numerical tests screened pairs of changes, rational reconstruction yielded candidate integer spans, and a skyline search tried to place the pieces. Some results came from expanding a corner of a previously checked solution. The validity of the final tilings does not rely on the numerical screening.

**Verification.** Extract and run `python -B verify.py` (Python 3.10+, standard library). Supply the unmodified 2017 ZIP path as an optional argument to verify the 37 original counts too. The checker tests coverage, non-overlap, gcd, the encoding and the coordinate files.

**Credit.** Ed Pegg Jr., Stuart Anderson and the contributors to [Squaring.net](https://www.squaring.net/quilts/mrs-perkins-quilts.html), [2017 ZIP](https://www.squaring.net/downloads/MrsPerkinssQuilts.txt.zip), SHA-256 `ea43c7728ada8bec7fe93d4ffc3dfa88f3b37f0b6be9a36e1e8ea1b1b64bb98a`. AI tools assisted with programming, verification and documentation. See [attribution](NOTICE.md).


## Example: 833 in 26 squares

![An 833 by 833 dissection using 26 integer squares](figures/833.svg)

## Reusable search code

`python -B search.py 833 20` tests 20 seeded network variations of our 833 layout. It needs NumPy, whereas verification does not. The demonstration uses only the 37 layouts in this repository and prints candidates, not record claims. It omits the large original sweep, its evolving starting pool, and all third-party input files.
