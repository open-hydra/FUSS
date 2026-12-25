# Null faces on the six wall faces of a block

`null_face.py case <dir>` writes the case: one block of 2 × 2 × 2 Cartesian cells of 1 cm at 300 K, with a wall (302) on
each of its six faces at its own temperature (face 1 at 400 K, face 2 at 500 K, …, face 6 at 900 K) on three of the face's
four cells and a null face (type 0) on the fourth. The six null cells take each of the four places of a face's cells at
least once. One forward-Euler step (the input file of the patch test).

The wall file `OUTPUT/wall.tec` holds a zone per face; the cell of a null face has no record, and its values are 0. The
test `NullWallFace` (`run_null_face.sh`) runs the case with the allocator settings below and checks, on each face, that
the null face's cell holds `Tw = qw = 0` and the three other cells their wall's temperature, and that no value of the file
is the fill or NaN (`null_face.py check`).

A solver that left those values unwritten writes there what the allocator left in the memory, which is often 0 too. To
see such values, run with glibc's fill of new blocks on and its per-thread cache off (the cache hands a block out without
the fill); a value left unwritten is then written `0.17838867517321418E+128` (every byte `0x5a`):

```bash
python3 null_face.py case /tmp/null_face
cd /tmp/null_face && MALLOC_PERTURB_=165 GLIBC_TUNABLES=glibc.malloc.tcache_count=0 <FUSS binary>
python3 <this folder>/null_face.py check OUTPUT/wall.tec
```

## Run the test

```bash
bash run_null_face.sh . /tmp/null_face_test <FUSS binary>
```
