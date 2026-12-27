# meshiges
This filter reads the 3D models of IGES files and passes their surfaces on to meshstep as STEP, which cuts them into triangles, for mesh3d to draw them as a picture or as an interactive scene.

Name the three filters: `with="meshiges_1;meshstep_1;mesh3d_1"`. This one only turns the
surfaces of the file into those of a STEP file; [meshstep](https://github.com/Bevara/meshstep)
cuts them into triangles, and [mesh3d](https://github.com/Bevara/mesh3d) draws.

| Read | Not read |
|---|---|
| trimmed and bounded surfaces (entities 143 and 144), solids and shells (186, 514, 510), surfaces that nothing cuts; planes, B-splines, also rational, ruled, extruded and turned surfaces, spline patches, offsets, cylinders, cones, spheres and tori; groups and copies (308, 408, 184), placements, units, colours, hidden entities | models made of lines only, dimensions and notes, solids given as operations between simple bodies, the compressed and the binary form |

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

Once built, you can use and distribute meshiges_1.wasm with your universal tags.

## Documentation

For more details, please visit our documentation at https://bevara.com/documentation/develop/.
