# Space-time as evolving space

An interactive note on the ADM formalism of general relativity: space-time cut into sheets, lapse and shift, extrinsic curvature, Einstein's equations as constraints and evolution, simulations, and boundary terms. The models are three-dimensional and can be turned.

**To read it, open `index.html`** in a current browser with WebGL 2. Nothing has to be installed and no network is needed. To share it, copy or zip the whole folder (`src/` may be left out), or put the folder on any static web host.

## Where things are

| Path | Content |
|---|---|
| `index.html`, `*.html` | cover and chapters (generated) |
| `scenes/`, `live/`, `assets/` | 3D models, simulations, styles and libraries (generated) |
| `src/chapters/*.tex` | the text; `order.json` is the chapter order, `blurbs.json` the line for each chapter on the cover |
| `src/notes/*.tex` | for each figure, the text under "The mathematics of this figure" |
| `src/gl.js`, `src/note.js` | the drawing engine, and the runtime of the figures (controls, camera, labels) |
| `src/pack.py` | compact, lossless storage of the models computed beforehand |
| `src/scenes/` | the models: `registry.py` lists those computed beforehand, each `.js` file is one computed in the page |
| `src/live/` | the simulations and their common frame `shell.html` |
| `src/checks/` | exact checks of the formulas |
| `src/macros.tex` | the colour macros |
| `src/updated.json` | when the content of each page last changed (UTC); written by the build, shown at the foot of the pages |
| `src/site.json` | author, year, and the address of Blau's lecture notes |

Never edit generated files; change `src/` and build.

## Build and test

Needs Python 3 with `numpy`, `sympy`, `fonttools`, and a TeX installation with `latex`, `dvisvgm`, `preview` and Latin Modern.

```bash
python3 src/build.py          # everything; "text" builds the chapters only
python3 src/test_links.py     # links, no network access, no private data, no formula left as plain text
cd src && python3 checks/dynamics.py    # likewise for each file in checks/
python3 -m http.server 8765 --bind 127.0.0.1    # in this folder; then test in the browser as src/test_page.js explains
```

## Order of the argument

0. `conventions`: colours, symbols, signs, units, and the space-time that most curved figures share; not numbered as a chapter
1. `models`: two systems with Hamilton's equations: a thrown ball, then the Maxwell field in flat space-time (momentum and primary constraint, Gauss law, free potential, the smeared Gauss law as generator of the gauge transformations, two polarisations, flat 3-space as Cauchy surface, and an initial value problem evolved from its data)
2. `dirac`: Dirac's method with two small systems (two beads, a ball with its own clock): primary and secondary constraints, first and second class, gauge orbits, counting, gauge conditions, time as a gauge; compared with the Maxwell field and gravity
3. `slices`: why slice, the time function and the three properties that make it a time, the unit normal, sheets that carry initial data (Cauchy surfaces), why the time function is not unique, what has to be found
4. `foliations`: spheres and cylinders, then the general map, its curves and its two kinds of tangent vectors
5. `lapse-shift`: four steps (fixed sheets; normal and tangent plane; new labels on the same sheets, with the changes of coordinates that keep a foliation; the time direction split into lapse and shift; the lapse from the time function); examples with only a shift and only a lapse
6. `metric`: line element, components, inverse, volume; a change of coordinates that does not keep the sheets, as a boost at each event; whether the time direction must be timelike
7. `curvature`: extrinsic curvature as bending and as rate of change
8. `example`: the curved sheet, with everything at once
9. `constraints`: constraints and evolution equations; what no equation determines; the ball, the Maxwell field and space side by side, with the count of degrees of freedom; which parts are kinematics, dynamics and input
10. `evolution`: what initial data look like; which symmetry lets a sheet be drawn or embedded; three simulations, each told in the same five parts (the space-time, the data on the first sheet, the slicing, what to watch, what is exact and what numerical) and with a statement of its symmetry
11. `boundaries`: the full action (Einstein-Hilbert and Gibbons-Hawking-York) and its three parts after the Gauss-Codazzi split, Hamiltonian, Hamilton's equations (the definition of $K_{ab}$ becomes one half, six of Einstein's equations the other), how the momentum depends on the action ($f(R)$ as example), the Hamiltonian as constraints only and the two questions this raises, why the split fixes no gauge, the smeared constraints and what two pushes of a sheet leave when their order is changed, when a gauge is fixed; then the two boundary terms, from Gibbons-Hawking-York and from Gauss-Codazzi, evaluated on each piece of the boundary: first closed sheets, then sheets with a timelike edge, then corners; the energy read at the edge, and why closed sheets have none
12. `formulas`: all results on one page; update it when a chapter gains a result

Each chapter uses only what comes before it. It ends with a `summary` that states the one idea to keep, in words, not a list of its results.

## Writing a chapter

The `.tex` files use a small part of LaTeX; the build stops at anything it does not know.

- Text: `\title`, `\lead`, `\section`, `\subsection`, `\emph`, `\textbf`, `itemize`, `enumerate`, `tabular` (first row is the heading), quotes as ``` ``...'' ```. `\purple{..}`, `\green{..}`, `\orange{..}`, `\blue{..}`, `\magenta{..}` colour words like the arrows they name.
- Formulas are never broken by TeX: split a long one with `aligned`; the page test reports one that is too wide.
- Formulas: `$...$`, `\[...\]`, and numbered `\begin{equation}\label{eq:x}\blau{21.16}\key ... \end{equation}`. `\blau` gives the number in Blau's lecture notes and `\key` highlights a main result; both are optional. No `\begin` inside `$...$`.
- Maxwell's theory and constraints are written with indices: $\partial_aE^a$, $\epsilon^{abc}\partial_bB_c$, $\partial_a\Psi$, and no $\nabla\cdot$, $\nabla\times$, $\vec E$. The sign $\nabla$ is kept for the covariant derivatives $\nabla_\alpha$ and $\bar\nabla_a$.
- Colours in formulas: `\cn` normal and lapse, `\cs` shift, `\ct` time direction at fixed labels, `\cx` displacement, `\cy` second coordinate, `\ce` tangent vectors.
- Boxes: `derivation` (folded), `remark`, `example`, `summary`, each with a title in braces.
- Links that leave the note: only `\lecturenotes{text}`, to the page of Blau's lecture notes; the address is in `site.json`.
- References: `\eqref{x}` for `eq:x`, `\chapref{id}`, `\figref{scene}`.
- Figures: `\scene{name}{caption}` and `\live{name}{caption}`. The caption says what to look at and what the control does.
- The mathematics of a figure: `src/notes/name.tex`, shown folded under the caption. The build stops if it is missing. It says what is drawn and from which formulas, how the readings are computed, which numerical method is used with what accuracy, and what is only a choice for the drawing. For an evolving sheet it also states the symmetry, and whether the drawing is an embedding, a section or neither. No numbered equations; refer to those of the text. When a figure changes, change its note, and check new formulas in `src/checks/figures.py`.

## Adding a model

*Computed beforehand:* write a function that returns `traces`, `labels` and `num` (the class `Scene` in `src/scenes/adm.py` helps), and add it to `SCENES` in `registry.py` with its controls. There is one frame per setting; the last control runs fastest.

*Computed in the page,* for continuous sliders: write `src/scenes/name.js`, which returns `{controls, cam, box, frame(v)}`; see `constraint.js`. A file that starts with `//@hill` gets the shared geometry and drawing helpers of `src/hill.js`. A slider with `play: seconds` gets a Play button. With `panels: [title, ...]` a figure shows several diagrams with one set of controls and one camera, and `frame` returns `{panels: [frame, ...], num}`; see `relabel.js`. Formulas are written as ``tex`...` `` and texts containing `$...$` as ``txt`...` ``, and are typeset by the build.

*Simulations:* one file in `src/live/` with styles, body and one script. Use `$...$` in the body and `«...»` inside script strings that are set as `innerHTML`.

*Keep the page light.* Nothing is drawn unless something changes, and a model far from the screen gives its memory back. `gl.js` knows surfaces, triangle meshes, arrows, light cones, lines and points; its header lists the attributes. Give arrows and cones by their vectors (class `Mesh`), not as triangles. A model with large frames can set `split=1`, which stores the frames of each value of its first control in a file of its own. In a simulation, call `nextFrame(f)` instead of `requestAnimationFrame(f)` for playback, so that it pauses when it is off the screen. Savings must not change a formula, a grid or a reading.

Purple is always the normal, green the shift, orange the time direction, and dark grey a vector that lies in a sheet. In `models` and `dirac` blue is a position, orange a momentum (also the electric field), green a free function, magenta the magnetic field. Sheets are light purple and light cones yellow.

## Credits

The note grew out of Matthias Blau's [*Lecture Notes on General Relativity*](http://blau.itp.unibe.ch/Lecturenotes.html). It uses his notation, conventions and equation numbers, and the treatment in chapters 5 to 7, 9 and 11 follows his sections 18.4 and 21.1 to 21.12, and the Maxwell part of chapter 1 his section 21.5, several derivations step by step. The theorems on time functions quoted in chapter 3 are due to S. W. Hawking (1968) and R. Geroch (1970). Chapter 2 presents the method of P. A. M. Dirac (1964), in an order and partly a notation that follow H. J. Rothe and K. D. Rothe, *Classical and Quantum Dynamics of Constrained Hamiltonian Systems* (2010). The corner terms follow G. Hayward (1993) and S. W. Hawking and C. J. Hunter (1996). The wording, models and simulations were made for this note. It is an independent work that he has not reviewed.

The font is Latin Modern; its licence is in `THIRD-PARTY.md`. No other library is used.

## Licence

Text, figures and models: CC BY 4.0. Code: MIT. See `LICENSE.md` for what falls under which.

## Publishing

`src/site.json` holds the author name and the year. After a build the name appears on the cover and in `LICENSE-MIT.txt`; if it is empty, it is left out. The folder is ready for GitHub Pages: make it the root of a repository and choose "Deploy from a branch", folder `/ (root)`. `.nojekyll` tells GitHub to serve the files as they are.
