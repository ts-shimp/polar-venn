# Polar symmetric Venn diagrams with 11, 13, 17 and 19 curves

Archived on Zenodo: [doi.org/10.5281/zenodo.25701651](https://doi.org/10.5281/zenodo.25701651)
(version 1.0.0, with 11 and 13 curves only)

This repository contains Venn diagrams that are **simple, monotone, rotationally symmetric and polar
symmetric** at the same time, with the programs that found and checked them:

| Curves | Diagrams | Also checked independently |
|---|---|---|
| 11 | 43 | yes |
| 11 | 1,515 more from a longer search | no |
| 13 | 1 | yes |
| 17 | 4 | yes |
| 19 | 1 | yes |

Every diagram passes the checkers in this repository. The independent check was made by Chris Dzoba
(see [Acknowledgements](#acknowledgements)).

<img src="figures/polar-venn11.png" width="600" alt="A polar symmetric Venn diagram with 11 curves, one of them drawn in bold">

*The first diagram in `data/polar11.txt`. All 11 curves are rotated copies of the bold one.*

<img src="figures/polar-venn19.png" width="600" alt="A polar symmetric Venn diagram with 19 curves, coloured by the number of curves around each region">

*The diagram with 19 curves. It has 524,288 regions, too many to draw the curves, so the colour shows
how many curves each region is inside, from 1 (outside, purple) to 19 (centre, red).*

<img src="figures/polar-venn19-strip.png" width="800" alt="A small part of the 19-curve diagram, unrolled, with all curves drawn">

*One hundredth of one sector of the same diagram, unrolled, with the outside at the top. All the curves
are drawn, one of them in bold. `figures/` has the same two pictures for 17 curves.*

## What the words mean

A Venn diagram with n curves has exactly one region for each of the 2^n combinations of
"inside" and "outside".

- **Simple**: no more than two curves cross at any point.
- **Monotone**: every region inside k curves (0 < k < n) touches a region inside k-1 curves and a
  region inside k+1 curves.
- **Rotationally symmetric**: turning the diagram by 1/n of a turn gives the same diagram.
- **Polar symmetric**: drawn on a sphere, with the outermost and innermost regions at the poles, the
  diagram is unchanged by a half-turn about an axis through the equator, up to relabelling the
  curves. The half-turn exchanges the two poles.

## Background

- "Find a polar symmetric 11-Venn diagram" is on the list of open problems in Ruskey and Weston's
  [Survey of Venn Diagrams](https://www.combinatorics.org/files/Surveys/ds5/VennOpenEJC.html).
- In 2012, writing about 11 curves, Mamakani and Ruskey noted that "no polar symmetric Venn diagrams
  are yet known" ([arXiv:1207.6452](https://arxiv.org/abs/1207.6452), Section 4). With 7 curves, six
  examples are known.
- Theorem 2 of the same paper says that a monotone simple symmetric diagram with more than 7 curves
  cannot be both polar symmetric and crosscut symmetric. None of the diagrams here is crosscut
  symmetric, as the theorem requires.

We have not found an earlier example with 11 or more curves, but we may have missed one. In December
2026, Khalegh Mamakani, who discovered simple symmetric 11- and 13-Venn diagrams, knew of no earlier
record of polar symmetric ones (personal communication). If you know of an earlier example, please
open an issue.

For 17 and 19 curves, we checked the 22 diagrams published in
[dzoba/venn17](https://github.com/dzoba/venn17) (nine with 17 curves and 13 with 19, commit `d0a2294`).
None of them is polar symmetric.

## Data

| File | Contents |
|---|---|
| `data/polar11.txt` | 43 diagrams with 11 curves, one per line, 186 integers each |
| `data/polar13.txt` | 1 diagram with 13 curves, 630 integers |
| `data/polar17.txt` | 4 diagrams with 17 curves, 7,710 integers each |
| `data/polar19.txt` | 1 diagram with 19 curves, 27,594 integers |
| `data/sector-json/` | the same 49 diagrams, in the sector format of [dzoba/venn17](https://github.com/dzoba/venn17) |
| `data/polar11-more.txt` | 1,515 further diagrams with 11 curves from a later, longer search |
| `data/control7.txt` | the 23 simple monotone symmetric diagrams with 7 curves, used to test the checkers |

**Format.** Each line is one sector (1/n of a turn), written as a sequence of crossings. The integer
j, from 1 to n-1, swaps the j-th and (j+1)-th curves counted from outside. Repeating the sector n
times gives the whole diagram.

**These are examples, not a complete list.** The 1,515 further diagrams took 28 minutes of computing
(four runs of 7 minutes). They are all different from each other and from the first 43, and only one
diagram was found twice, so there are probably very many more. With 17 and 19 curves too, a short
repeat of the last step of the search finished other diagrams, which are not included here.

## Check the data

Python 3 is enough; no packages are needed.

    python3 check/run_all.py

This takes about a minute. It checks the 49 diagrams and also tests the checkers themselves: they must
find exactly 6 polar symmetric and 2 crosscut symmetric diagrams among the 23 with 7 curves, and must
reject damaged data. The parts can be run separately:

    python3 check/verify.py 11 data/polar11.txt      # all four properties
    python3 check/distinct.py 11 data/polar11.txt    # number of different diagrams
    python3 check/crosscut.py 11 data/polar11.txt    # crosscut symmetry

The same commands work for the other files. `verify.py` takes about a minute for
`data/polar11-more.txt` and half a minute each for 17 and 19 curves.
"Different" means not the same under rotation, mirror image, exchange of the poles or relabelling the
curves.

## Run the search

    gcc -O3 -march=native -ffast-math search/search.c -o venn-search -lm
    ./venn-search 7 1 5 0.3 0.1 100000 0.6 60 > found7.txt
    ./venn-search 11 7 20 0.3 0.1 3000000 0.6 1000 > found11.txt
    ./venn-search 13 2 200 0.20 0.13 200000000 0.5 > found13.txt

The arguments are: number of curves, random seed, time limit in seconds, start temperature, end
temperature, steps per run, weight of duplicated regions, and number of diagrams wanted. With 7
curves the search finds exactly the six known polar symmetric diagrams. With 11 curves it finds one
every few seconds. Results for a given seed can depend on the compiler and processor.

Both symmetries are built in: a sector is a half sector followed by its image under the half-turn, so
only half a sector has to be found. The program changes the half sector in small steps (simulated
annealing) until no region is missing and none appears twice.

This program is too slow for 17 and 19 curves. The faster programs that found those diagrams, and the
steps that worked, are in [`search/large/`](search/large/README.md).

## Draw a diagram

    pip install numpy pillow
    python3 figures/draw.py 19 data/polar19.txt whole.png
    python3 figures/draw.py 19 data/polar19.txt part.png 1 1600 strip 0.40 0.41

The pictures with 17 and 19 curves were made this way. Those with 11 and 13 curves came from an earlier
program.

## How this was made

Shimpei Tsubota, an engineer who enjoys these diagrams, asked the questions and directed the
work. Claude (Anthropic) wrote and ran the search, the checkers and the drawings, and did much of the
literature review, in December 2026. The checks are computer programs; there is no formal proof (for
example in Lean).

## Acknowledgements

Thanks to Chris Dzoba, who checked 49 diagrams, those in `data/polar11.txt`, `data/polar13.txt`,
`data/polar17.txt` and `data/polar19.txt`, with three programs separate from the ones here. All of them
have the four properties, the 43 diagrams with 11 curves are all different, so are the four with 17
curves, and none of the 49 is crosscut symmetric. The 1,515 diagrams in `data/polar11-more.txt` were not
part of this check. Chris Dzoba also suggested the crosscut test and publishing the data.

## Licence

MIT, for the programs, data and figures. See `LICENSE`.

## How to cite

Shimpei Tsubota, *Polar symmetric Venn diagrams with 11, 13, 17 and 19 curves*, version 1.1.0, Zenodo,
2026. DOI: (to be added after the release)
