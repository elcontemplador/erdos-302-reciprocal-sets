# Optional generation of certificates

The published witnesses and trees are the inputs to the proofs. Checking them uses only Python's standard library. The programs here explain how to search for new ones. Run in this directory with a fresh `tmp` directory. Keep assertions enabled.

The tested environment used Python 3.13, NumPy 2.5.5, SciPy 1.18.1, highspy 1.16.1 and a C compiler (Zig 0.14.1 in C mode on Windows). On a Unix-like system use, for example,

```sh
mkdir tmp
cc -std=c99 -O3 -fPIC -shared odd.c -o tmp/odd.dll
cc -std=c99 -O3 -fPIC -shared greedy.c -o tmp/greedy.dll
```

The filenames are fixed even on Unix. On Windows the compiler flags were `zig cc -target x86_64-windows-gnu -shared -O3` followed by the source and output options above. The two C libraries serve separate purposes. Each call uses a single thread. No shared library is distributed.

## Exact extrema

```sh
python -B rebuild.py 2028
```

Choose a height with its own `.xz` file in [finite](../finite/). The program derives the remaining budget from the table, launches a search, compresses its tree under `tmp` and rechecks the result with the public checker. A machine-dependent pivot order can change the tree. The program stops if the exploration limit is reached, or if the same output prefix already exists. The test only checks the new lower bound on omissions. The full table checker separately validates the upper witness.

* `model.py` generates triples by their primitive shapes and reduces the instance. `witness.py` searches for small covers by removing low-cost vertices and repairing uncovered edges. An unsatisfied edge gains weight to discourage cycling. In the actual exploration, solutions of nearby instances were also used as starting points. New feasible solutions found during branching were used to correct the proposed jump locations.
* `explore.py` adds two-hit constraints. `cycles.py` uses a shortest-path relaxation on two copies of the vertex set to find violated odd collections. `fastodd.py` and `odd.c` propose additional collections at selected nodes. They may miss useful cuts. Each retained cut has its own proof in the archive.
* `prove.py` and `dynamic.py` branch on one vertex at a time. Each node uses HiGHS to obtain candidate row weights. The code tries integer scales, checks their implied bounds, and records the first sufficient vector. `compact.py` removes unused rows, renumbers the rest, encodes the tree in preorder and compresses it. None of the floating point computations are trusted by the checker.

## Lower bounds at large heights

For the initial 608 sets run

```sh
python -B build.py 23
python -B sharpen.py 6 13
```

For a quick small example use `build.py 6` and `sharpen.py 6 6`. The first command places one file per block in `tmp/interval`, skipping existing files. The second puts improved small blocks in `tmp/refine`. The published sets use these refinements for blocks 6 through 13, with the original greedy blocks for the rest. The largest greedy run uses substantial memory. The checker works directly on compact membership words.

The dynamic greedy rule in `greedy.c` repeatedly takes a maximum weighted degree vertex, removes all incident edges and updates the heap. It then considers vertices for insertion in reverse order, rejecting any insertion that completes a triple. We tried other orders on the small instances and kept the best results. The small-block polishing stage uses the search in `witness.py`. Its stopping targets included [Koch's table through 1781](https://doi.org/10.5281/zenodo.24446808) and our own table. The first is optional here, in two-column format as `tmp/prev302.txt`. Targets are used only for stopping. For our range the script uses the published witness of the corresponding plateau as a seed.

Time limits and starting covers affect local search. These programs describe a method for generating witnesses, without promising identical bytes. To check alternative witnesses, assemble the 19 files in a separate directory and run `python -I -B ../interval/prime_audit.py PATH`. The proof in the repository uses the supplied files, independently of any search history.
