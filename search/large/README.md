# Search for 17 and 19 curves

These programs found the diagrams in `data/polar17.txt` and `data/polar19.txt`. As in `../search.c`, both
symmetries are built in and simulated annealing removes the *defects*: missing regions and duplicated
regions. They are faster because the diagram is stored as linked crossings, so that one step takes the
same time however large the diagram is.

Slowly raising the penalty for duplicated regions, and finishing with a separate closing stage, are ideas
from Chris Dzoba's search for 17, 19 and 23 curves ([arXiv:2609.26546](https://arxiv.org/abs/2609.26546)).

| File | Purpose |
|---|---|
| `anneal.cpp` | the annealing program |
| `close.cpp` | removes the last few defects; it only tries steps that touch one, and melts a small part of the diagram at a time |
| `skeleton.cpp` | tests whether the outer curves of a saved state leave a place for every region |

    g++ -O3 -march=native -w anneal.cpp -o anneal
    g++ -O3 -march=native -w close.cpp -o close
    g++ -O3 -march=native -w skeleton.cpp -o skeleton

Options are given as pairs, such as `seed 1`. `in` and `out` name saved states, and finished diagrams are
added to the `sol` file. After each run the programs print the defects as `missing/duplicated` for each
number of curves k = 1, 2, ..., (n-1)/2; regions inside k and n-k curves are counted together.

**The search depends on luck.** Most runs stop with a few defects left, and need other seeds or a new
start. Results for a given seed can also depend on the compiler and processor. Always check a finished
diagram with `check/verify.py`.

## 17 curves

    ./anneal n 17 pi .05 wa 3 wk 4 wl 1 l0 .5 l1 .7 T0 .5 T1 .13 steps 5e9 one 1 secs 1500 seed 1 out a.bin sol found17.txt
    ./close n 17 in a.bin out b.bin sol found17.txt seed 2 T1 .115 l0 .65 l1 .75 Th .165 time 400000 secs 500

The first command takes about 3 minutes and usually leaves 10 to 20 defects. Go on only if the first
three or four pairs are `0/0`. Repeat the second command from `b.bin` with new seeds. The first diagram
took about an hour and a half on four processor cores, including the time spent on finding good settings.

`cooled17.bin` is a saved state on the way to the first published diagram. It is the quickest way to see
the search succeed: with `in cooled17.bin`, three of four runs of the second command finished a diagram
within 100 seconds, all different and none of them in `data/polar17.txt`. Starting from nothing is much
harder. In a later test of two new starts, neither was finished after 15 to 20 minutes; the better one
came down to one defect.

## 19 curves

What matters most is the *skeleton*, the arrangement of the outermost six curves. If it has a defect, or
leaves no place for some region, the last defects cannot be removed later. We made many skeletons, kept
one, and cooled only that one slowly.

    # 1. a hot start (about 20 seconds); go on only if the first three pairs are 0/0
    ./anneal n 19 pi .05 wa 3 wk 4 wl 1 one 1 secs 600 seed 1 T0 .7 T1 .34 l0 .5 l1 .55 steps 6e8 out a.bin
    # 2. build the skeleton; keep it if the first six pairs are 0/0 and "skeleton" reports
    #    0 classes with 0 places for k3 to k6 (about 1 in 20 of those that passed step 1)
    ./anneal n 19 pi .05 wa 4 wk 8 wl 1 one 1 secs 900 in a.bin seed 2 T0 .5 T1 .3 l0 .5 l1 .57 steps 2.5e9 out b.bin
    ./skeleton 19 b.bin
    # 3. cool slowly (about 20 minutes)
    ./anneal n 19 pi .05 wa 3 wk 8 wl 1 one 1 secs 7200 in b.bin seed 3 T0 .28 T1 .135 l0 .57 l1 .7 steps 2e10 out c.bin sol found19.txt
    # 4. remove the last defects; repeat with other seeds
    ./close n 19 in c.bin out d.bin sol found19.txt seed 4 T1 .12 l0 .65 l1 .72 mt .7 Tr .15 Th .19 time 40000 w0 .03 w1 .25 vb 50 secs 600

Two saved states of the run that found the published diagram are included: `skeleton19.bin` after step 2
and `cooled19.bin` after step 3. From `cooled19.bin`, one of four runs of step 4 finished the published
diagram in about 3 minutes. In a later repeat, one of four more runs finished a different diagram in about
4 minutes. The others stopped with a few defects left.
