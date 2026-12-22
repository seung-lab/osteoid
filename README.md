# osteoid

Skeleton object used for representing neurons, adjacent cells, and organelles. 

Osteoid is the Skeleton code from [CloudVolume](https://github.com/seung-lab/cloud-volume) refactored into its own library.


## Installation

```bash
pip install osteoid
```

## Examples

```python
import osteoid

skel = osteoid.load("skeleton.swc")
osteoid.save("skeleton.swc", skel)

from osteoid import Skeleton, Bbox

skel = Skeleton(vertices, edges, radii=radii)

# you can specify a transform to e.g.
# convert the skeleton into a physical space
# with, in this example, 16x16x40 nm^3 resolution

matrix = np.array([
  [16, 0, 0, 0],
  [0, 16, 0, 0],
  [0, 0, 40, 0],
], dtype=np.float32)

skel = Skeleton(vertices, edges, radii=radii, transform=matrix)
skel = skel.physical_space() # applies transform to vertices
skel = skel.voxel_space() # removes transform from vertices

# skeleton functions

l = skel.cable_length() # physical length of the cable
comps = skel.components() # connected components
paths = skel.paths() # convert tree into a list of linear paths
skel = skel.downsample(factor) # factor must be a pos integer
skel = skel.average_smoothing(7) # smooths over a window of e.g. 7 vertices

skel2 = skel.crop([ minx, miny, minz, maxx, maxy, maxz ])
skel2 = skel.crop(Bbox([minx, miny, minz], [maxx, maxy, maxz]))

G = skel.to_networkx() # converts edges to an nx.Graph()

binary = skel.to_precomputed() # Neuroglancer compatible format
swc = skel.to_swc() # Neuroglancer compatible format
skel = Skeleton.from_swc(swc)
skel = Skeleton.from_precomputed(binary, segid=1, vertex_attributes=[
      {
        'id': 'radius',
        'num_components': 1,
        'data_type': 'float32',
      },
])

# Cross-format transform from Navis. More efficient than 
# using SWCs as an interchange medium. Navis is more fully featured,
# and written with a lot of love by Philipp Schlegel and others.
# Consider using it and citing them: https://github.com/navis-org/navis
skel = Skeleton.from_navis(navis_skel)

# remove duplicate vertices and optionally disconnected vertices
skel = skel.consolidate() 
skel2 = skel.clone()

# visualize, requires either matplotlib or microviewer+vtk installed
skel.viewer() # select library automatically

skel.viewer(color_by='radius', library='matplotlib')
skel.viewer(color_by='cross_section', library='matplotlib')
skel.viewer(color_by='component', library='matplotlib')

# gpu accelerated, fewer features, colors by component
skel.viewer(library='vtk')
```

## `ostd` Format

This repo also includes the specification and implementation of the `ostd` format which is an efficient format for transmitting skeletons that may have loops with complex vertex attributes.

You can save and load `ostd` files by simply using `skel.save("name.ostd")` and `skel = osteoid.load("name.ostd")` so long as the ostd extension is present. 

You can take advantage of the format by using `osteoid.formats.ostd.OstdSkeleton` to specify e.g. draco compression of vertices, to specify the geometric frame, append additional parts to a file, read metadata without recomputing features, and more!

See [SPEC](https://github.com/seung-lab/osteoid/blob/main/osteoid/formats/ostd/SPEC.md) for more information about the format.

### CLI

You can inspect `ostd` files using the CLI (version 0.8.0 shown below):

```bash
$ ostd --help

  convert     Convert a skeleton from one format to another.
  convertall  Convert many skeletons from one format to another.
  ids         Prints all unique ids in the potentially multi-part ostd file.
  info        Print basic information about this file.
  license     Prints the license for this library and cli tool.
  view        Visualize an .swc, .ostd, or .npy file.

$ ostd convert NAME.swc NAME.ostd # and vice versa

$ ostd info NAME.ostd # prints information

magic:             b'ostd'
version:           0

id:                0

num verts:         48184
num edges:         48183

num components:    1
cable length:      10801181.000 nm
graph type:        TREE

vertex dtype:      F32
edge dtype:        U16

vert compression:  NONE
edge compression:  NONE

current space:     0
has_transform?:    False
coord frame:       +X-Y-Z

header bytes:      80 bytes
vertex bytes:      578212 bytes
edge bytes:        19754 bytes
attr header bytes: 66 bytes
total bytes:       839040 bytes

crc16:             24853

Spaces Available:
0: PHYSICAL, nm

attributes:
radius (nm, float32)
vertex_types (dimensionless, uint8)

num parts: 1
```




