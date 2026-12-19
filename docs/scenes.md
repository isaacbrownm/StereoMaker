# Scenes: a stereogram from a short text file

A scene is a text file with one thing per line, in metres and plain words. The engine reads it, fits it into a
picture that fuses, renders it, checks the result the way the eyes will, and says in words what it changed and what
it found.

```
gcc -O2 -march=native -fopenmp src/main.c src/stracer.c -o stracer -lz -lm
./stracer lake.txt                     # -> lake.png, lake_depth.png, lake_report.txt
./stracer lake.txt out.png 960 540     # another name and size
./stracer lake.txt --8k --best         # 8K: 7680 wide at the scene's shape (7680 x 4320 for 16:9)
./stracer lake.txt --draft             # a quick look (also --good, --best)
```

The command exits with the number of problems in the report (0: none).

## An example

```
# a lake at dusk
picture 1920 1080
mood dusk
ground grass
water level=-0.3 shore=14 lilies=0.3
mountains distance=600 height=120 snow=0.6
sphere name=orb at=0.1,0.35,7 radius=0.15 material=marble
lamp at=-0.2,0.25,9 color=candle brightness=0.3
box name=hut at=0,11 size=0.5,0.4,0.5 material=wood turn=20
rock at=0.2,-0.3,25 size=1.5,1,1.2
model file=duck.glb at=0.1,5 size=0.2
```

## How a line is read

- The first word says what the line is. The rest are `key=value` pairs, or for a few words, plain values
  (`ground sand`, `mood night`).
- `#` at the start of a word begins a comment, to the end of the line. (`color=#88aaff` is a colour, not a comment.)
- Lengths are in metres. They may carry a unit: `30cm`, `2m`, `1.5km`.
- Words and keys are not case sensitive. File names and `name=` values are.
- A line that cannot be read is reported with its number and left out. One mistake never costs the whole picture.
  Misspelt words, keys, colours, materials and moods get a "did you mean".

## Where things are

The viewer stands at x = 0, z = 0, eyes at the camera height (1.6 m unless set).

- **x** is to the right, **z** away from the viewer, **y** up. The ground is at y = 0.
- `at=x,z` stands a thing on the ground.
- `at=x,y,z` sets the height of its base.
- `turn=` turns a thing to the right, in degrees. `tilt=` turns it about the left-right axis, `roll=` about the
  front-back axis.

Everything must be in front of the viewer (z > 0). A thing wholly behind the viewer, or around them, is dropped and
reported.

**A stereogram repeats sideways.** The picture is one narrow strip of the world, repeated across: at 6 m it repeats
about every 0.3 m, at 25 m about every 2 m (the report gives the exact widths for each scene). Things farther apart
sideways than that land among each other's copies. So arrange a scene **in depth**: near things, middle things and
far things one behind another, each close to x = 0, like a diorama seen through a slot. The ground, water, mountains
and sky need no arranging; they run across the whole picture.

## The picture and the world

| Line | Keys (default) | What it does |
|---|---|---|
| `picture W H` | `width=` `height=` (1920 1080) | The size in pixels, 64 to 16384. `picture 8k` is 7680 x 4320. |
| `quality draft` | `draft`, `good`, `best` (good) | Draft is quick; best is clean enough to print. |
| `camera` | `height=` (1.6 m), `fov=` (33°, 10..90), `horizon=` (0.4: the share of the picture above it) | Where the eyes are. Leave `fov` unset and the fit may widen it (see below). |
| `mood day` | `day`, `golden`, `sunset`, `dusk`, `night`, `mist` (golden) | The light, sky and air together. |
| `sun` | `azimuth=` (0: behind the viewer, 90: from the right, 180: in the picture), `elevation=` (degrees), `strength=` (1), `color=` | Changes the mood's sun. |
| `sky` | `clouds=` 0..1, `stars=` 0..3, `milky=` 0..1, `aurora=` 0..1 | Changes the mood's sky. |
| `air` | `mist=` 0..1, `haze=` 0..1 | Changes the mood's air. |
| `exposure 1.2` | a number, 0.05..20 (1) | Brighter or darker than the automatic exposure. |
| `ground grass` | a material (grass); `ground none` for none | The ground, out to the far land. |
| `water` | `level=` (0 m), `shore=` (m), `lilies=` 0..1, `ripples=` 0..3 (1), `color=` | A lake to the horizon, below the eyes. With a ground, `shore=` is how far the ground reaches before the lake begins (water at `level=-0.3` shows past it). |
| `mountains` / `hills` | `distance=` (600 / 150 m), `height=`, `snow=` 0..1, `material=` | A range on the horizon; up to four. |

## Things

Every shape and model takes `name=`, `at=`, `turn=`, `tilt=`, `roll=`, `material=`, `color=` and `fit=`.

| Line | Its own keys (default) |
|---|---|
| `box` | `size=` one number or `width,height,depth` (1) |
| `sphere` | `radius=` (0.5) |
| `cylinder`, `cone` | `radius=` (0.5), `height=` (1) |
| `torus` | `radius=` (1), `tube=` (0.25, thinner than the radius) |
| `rock` | `size=` (1,0.7,0.9), `bumps=` 0..1 (0.5) |
| `fractal` | `size=` (1), `kind=` `bulb`, `box`, `menger`, `julia` or `kifs` |
| `panel` | `width=` (1), `height=` (1), `image=` a PNG file (found from the scene's folder) |
| `model` | `file=` a `.glb`, `.gltf` or `.obj` file; `size=` (its largest side, in metres) or `scale=`; `material=` or `color=` replaces what the model brings |
| `lamp` | `radius=` (5 cm), `brightness=` (1), `color=` (warm), `bulb=yes/no` (yes: a glowing bulb is seen); a lamp with `at=x,z` sits on the ground |

Torus, rock and fractal are curved shapes; a scene holds up to 64 of them. A scene holds up to 64 lamps.

Models: the importer reads glTF materials (colour, roughness, metalness, glow, and their PNG maps). JPEG maps cannot
be read; plain values stand in for them, and the report says so.

## Materials

`material=` takes one of these. `color=` changes its colour (for a glow, the colour of its light).

- **Plain:** `matte`, `plaster`, `paper`, `plastic`, `ceramic`, `lacquer`, `rubber`, `cloth`
- **Stone and wood:** `stone`, `rock`, `marble`, `brick`, `wood`, `bark`
- **Land:** `grass`, `leaves`, `moss`, `sand`, `dirt`, `snow`, `ice`
- **Metal:** `metal`, `gold`, `silver`, `copper`, `bronze`, `chrome`
- **Glass:** `glass`, `crystal`
- **Light:** `glow`, `neon`, `lantern`
- **Special:** `veil` (sheer cloth), `glitter`, `pearl` (a thin-film sheen), `phantom` (seen only in depth: it shows
  what lies behind it, at its own depth)

The defaults are `stone` for shapes, `rock` for rocks, `gold` for fractals and `paper` for panels.

## Colours

`color=` takes a name, `#rrggbb`, or `r,g,b` from 0 to 1.

white, black, grey (gray), red, crimson, orange, amber, yellow, gold, lime, green, olive, teal, cyan, sky, blue,
navy, purple, violet, pink, magenta, brown, tan, cream, ivory, silver, copper, bronze, warm, cool, candle, moon.

## What the engine does for you

You place things where they belong, at their real sizes. The engine then makes the picture fusible.

1. **The camera.** It sets the scale so the nearest thing stands just behind the picture. It squeezes the far
   distance so mountains and sky still fit the depth a stereogram can hold.
2. **The field of view.** It widens the view (up to 45°) until the widest group of things fits. Set `camera fov=`
   to stop this.
3. **The repeat.** A stereogram repeats sideways. A thing wider than the repeat at its distance would collide with
   its own copy. Such a thing is shrunk about its middle, and the report says by how much and how far away it
   could keep its size. Things that touch (a roof on its house, an orb on its post) are shrunk together. `fit=`
   chooses:
   - `shrink` (the default): shrink if too wide.
   - `keep`: never shrink. A thing reaching behind the viewer is kept this way.
   - `join`: part of the land. It runs across the repeat, and its texture joins its copies.
4. **Roundness.** Every compact thing keeps its own round depth, even where the far distance is squeezed.
5. **The check.** After rendering, it finds the depth the eyes would see at each textured pixel. It compares that
   depth with the meant one, thing by thing.

## Reading the report

Each line starts with a word:

- `error`: a line or a value could not be used. What was done instead is said.
- `fixed`: the fit changed something (the view, a size).
- `dropped` / `skipped`: something was left out, and why.
- `warning`: the picture may not fuse well there. The line says what to do.
- `note`: worth knowing (the repeat width, a model's size, JPEG maps left out).
- `picture`: how well the whole picture fuses.
- `ok`: a thing that fuses well.

The fusion figures:

- **"fuses at N%"**: of the pixels with texture enough to match, N% show the depth they should. Above about 80% fuses
  easily.
- **"shows almost no texture"**: a plain surface. The eyes can only fuse its outline. Give it a patterned material
  (stone, wood, grass, marble...) or more light.
- **"hard to fuse"**: much of it shows another depth. Glass, mirrors and fine repeating patterns do this.
- **"matches at two depths"**: a pattern repeats about as often as the picture does. The eyes may lock onto the
  wrong one.
- **"tiny in the picture"** / **"not seen"**: make it bigger, bring it nearer, or move it out from behind something.

## Writing a scene that fuses (a checklist, for people and AIs)

- Arrange things one behind another near x = 0, not side by side; keep each within the repeat width the report gives.
- Put the nearest thing 5 to 15 m away. A thing can be about a twentieth of its distance wide (0.5 m at 10 m).
- Prefer textured materials. Use glass, chrome and mirrors as accents, not as the subject.
- Use real sizes and let the fit shrink. If the report says a thing was shrunk a lot, move it farther away.
- With ground and water both, give `shore=`; things past the shore stand on the water (`at=x,-0.3,z` for a level of
  -0.3).
- Render with `--draft` first. Read the report, fix what it names, then render at `good` or `best`.
