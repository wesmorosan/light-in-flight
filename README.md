# Light in Flight

**Author:** [Wes Morosan](https://github.com/WesMorosan) · **Built with:** C++17, no libraries

![A beam of white light splits into its colors in a glass prism](docs/cover.webp)

A renderer that keeps track of *when* light arrives. It films a pulse of light while it crosses a bottle of
cloudy water, splits in a glass prism, or gets focused by a mirror and a glass ball.

Everything runs on the processor and is written in C++17. There are no libraries to install.

## Quick start

You need Windows and Visual Studio 2022 with C++ (any edition). In PowerShell, from this folder:

```powershell
.\build.bat
.\tests.exe
.\flight.exe render bottle --passes 40 --width 400 --height 225 --out results\bottle
.\flight.exe develop results\bottle.tof --out frames\bottle
```

The render above is a quick, grainy preview. The images here come from films of 800 x 450 with 320 passes for
`bottle`, 240 for `focus` and 1200 for `prism`. The last two also went through a filter that smooths colored grain,
which is not part of this program.

| The scene under ordinary light | When the light arrives | Streak image |
|---|---|---|
| ![Bottle](docs/bottle-photo.webp) | ![Arrival map](docs/bottle-arrival.webp) | ![Streak](docs/bottle-streak.webp) |

| Command | What it does |
|---|---|
| `flight list` | Shows the built-in scenes: `bottle`, `prism`, `focus` |
| `flight render <scene>` | Traces light and saves a film (`.tof`) |
| `flight develop <film.tof>` | Turns a film into PNG frames, a steady picture, an arrival map and a streak image |
| `flight sight <scene>` | Prints which point of the laser every image column really sees through glass and water |

A long render saves its progress every five minutes. Stop it whenever you like and start the same command
again: it continues where it left off, and the result is identical down to the last bit.

### Options worth knowing

| Option | Meaning |
|---|---|
| `--passes n` | More passes mean less noise and less blur |
| `--bins n`, `--begin m`, `--end m` | Number of frames, and the part of the film to keep, in meters of light travel |
| `--unwarp` | Use the clock at the scene. Without it, the film includes the way back to the camera, as a real one would |
| `--threads n` | Leave a few threads free if you want to keep using the computer |
| `--checkpoint s` | Seconds between two saved states |
| `--seed n` | Other random numbers, to estimate the noise |

## How it works

1. Pick one wavelength. Over all passes the wavelengths are spread evenly across the visible range.
2. Shoot pulses from the source. In fog and cloudy water every flight path is stored as a *beam*. On matte
   surfaces every hit is stored as a *point*. Both remember how long the light has been travelling, using the
   group index of the material and not the refractive index.
3. Send one ray per pixel. It collects the beams it passes and the points it hits, and sorts each contribution
   into the time slot in which it arrives.
4. Make beams and points a little smaller and start again. The noise averages out and the blur goes to zero.

This is progressive photon beams (Jarosz et al. 2011) with a clock, close to the transient version by Marco et
al. (2019). The kernel here acts only in space, never in time.

| File | Contents |
|---|---|
| `src/math.h` | Vectors, random numbers, phase functions, Fresnel, colors from wavelengths |
| `src/bvh.h` | Bounding volume hierarchy for triangles, beams and points |
| `src/scene.*` | Materials and the three scenes |
| `src/tracer.*` | The renderer |
| `src/film.*` | The film with its time slots, tone mapping, PNG output |
| `src/reference.*` | A separate, slow path tracer, used only for testing |
| `src/tests.cpp` | 39 checks |
| `src/main.cpp` | The command line |

## Tests

`tests.exe` takes about a minute and a half and returns a non-zero exit code if anything fails. Give it a name
to run one group. Nearly every check compares with an answer that can be written down:

- sampling, Fresnel equations, group index and color matching
- the acceleration structure against brute force
- a laser through a glass plate: position, time and brightness of the pulse
- a flash in the focus of a parabolic mirror, which has to leave as a flat front
- energy: what is absorbed plus what escapes equals what was sent
- a flash inside a white sphere, against repeated convolutions of the chord length distribution
- a laser in fog, against the closed form for single scattering
- a foggy room with a ball, against the reference path tracer

## Limits

- Paths add up as brightness, not as waves, so there is no interference or diffraction.
- Glass and water use Cauchy's two-number formula for the refractive index. The cloudiness of the water is
  chosen for a good picture.
- Beams have a width. It shrinks with every pass and never quite reaches zero.

## References

1. A. Velten et al. [*Femto-Photography: Capturing and Visualizing the Propagation of Light*](https://web.media.mit.edu/~raskar/trillionfps/). ACM Transactions on Graphics 32(4), 2013
2. W. Jarosz, D. Nowrouzezahrai, I. Sadeghi, H. W. Jensen. [*A Comprehensive Theory of Volumetric Radiance Estimation Using Photon Points and Beams*](https://wojtek.cs.dartmouth.edu/publications/jarosz11comprehensive.html). ACM Transactions on Graphics 30(1), 2011
3. W. Jarosz et al. [*Progressive Photon Beams*](https://wojtek.cs.dartmouth.edu/publications/jarosz11progressive.html). SIGGRAPH Asia 2011
4. J. Marco et al. [*Progressive Transient Photon Beams*](https://wojtek.cs.dartmouth.edu/publications/marco19progressive.html). Computer Graphics Forum 38(6), 2019
5. A. Jarabo et al. *A Framework for Transient Rendering*. SIGGRAPH Asia 2014
6. C. Wyman, P.-P. Sloan, P. Shirley. [*Simple Analytic Approximations to the CIE XYZ Color Matching Functions*](https://jcgt.org/published/0002/02/01/). Journal of Computer Graphics Techniques 2(2), 2013
7. B. Bitterli. [*Virtual Femto Photography*](https://benedikt-bitterli.me/femto.html)
