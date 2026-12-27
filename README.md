# meshstep
This filter reads the 3D models of STEP files (ISO 10303), turns their exact surfaces into triangles and passes them on to mesh3d, which draws them as a picture or as an interactive scene.

Name both filters: `with="meshstep_1;mesh3d_1"`. This one reads the file and gives the model as it is
in memory, without a file format between them; see [mesh3d](https://github.com/Bevara/mesh3d)
for how it is drawn.

| Read | Not read |
|---|---|
| the parts and assemblies of AP203, AP214 and AP242: solids and shells bounded by exact surfaces (planes, cylinders, cones, spheres, tori, B-splines, also rational, surfaces extruded or turned, offsets), and triangulated faces; placements, copies and mirrored parts; units; colours of parts and faces, hidden parts | models made of lines only, dimensions and annotations, transparency, solids given as operations between simple bodies, parts that are in other files, STEP-XML and compressed files |

It has no geometry library: the surfaces are cut into triangles by the few files of this
repository, to a 2,500th of the size of the model.

## Requirements

[CMake](https://cmake.org/) is used as a build system. To install it, follow
[Debian build instructions](developing_in_debian.md).

[Emscripten SDK](https://emscripten.org/) is required for building
WebAssembly artifacts. To install it, follow the
[Download and Install](https://emscripten.org/docs/getting_started/downloads.html)
guide:

```bash
cd $OPT

# Get the emsdk repo.
git clone https://github.com/emscripten-core/emsdk.git

# Enter that directory.
cd emsdk

# Download and install the latest SDK tools.
./emsdk install latest

# Make the "latest" SDK "active" for the current user. (writes ~/.emscripten file)
./emsdk activate latest
```

## Building the accessor

```bash
# Setup EMSDK and other environment variables. In practice EMSDK is set to be
# $OPT/emsdk.
source $OPT/emsdk/emsdk_env.sh

# Assuming you are in the root level of the cloned repo :
emcmake cmake .
emmake make
```

Once built, you can use and distribute meshstep_1.wasm with your universal tags.

## Documentation

For more details, please visit our documentation at https://bevara.com/documentation/develop/.
