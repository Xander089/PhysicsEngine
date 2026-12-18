# phys

A small 3D rigid body physics engine in C++20.

## Layout

```
physics/   core library (no rendering dependencies)
tests/     unit tests (Catch2)
demo/      raylib debug-drawing app
```

## Build

```bash
cmake -S . -B build -DPHYS_BUILD_DEMO=OFF
cmake --build build -j
ctest --test-dir build --output-on-failure
./build/demo/phys_demo
```

Options: `PHYS_BUILD_TESTS`, `PHYS_BUILD_DEMO`, `PHYS_WARNINGS_AS_ERRORS`, `PHYS_SANITIZERS`.

On Linux the demo needs X11/OpenGL headers:

```bash
sudo apt install libx11-dev libxrandr-dev libxinerama-dev libxcursor-dev libxi-dev libgl1-mesa-dev
```
