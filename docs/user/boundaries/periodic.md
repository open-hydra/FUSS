# Periodic Faces

A section `type = periodic` pairs two faces, given by their numbers in the mesh (`blocks`, the numbers of the zones of `mesh.tec`, and `faces`); both faces name the same section. ATLAS pairs the cells of the two faces in the order of their indices on the face, as AFUS does, and writes the `201` records of both faces:

```ini
[BCB-Block2]
phase = solid
face3 = per_1_6        ; side face of the sector ...
...
[BCB-Block7]
phase = solid
face4 = per_1_6        ; ... and the side face of the next sector, its image by the rotation of one sector
...
[per_1_6]
type   = periodic
blocks = 2 7
faces  = 3 4
```

The two faces must be images of each other by a rigid motion with that order of the cells (the side faces of a sector of a mesh built by rotation, or the two ends of one period): FUSS fits the motion and stops when they are not (see `201` above). A face periodic with another face of its own block gives the block twice (`blocks = 5 5`). In a mesh with the blocks of more than one phase (hydra) the records carry the numbers of the blocks in the BC file of the phase, as the connections.
