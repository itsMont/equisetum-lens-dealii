# ParaView guide

Step 1 writes a **`.pvd` collection** in `results/step-01/`. A `.pvd` file
lists all the `.vtu` snapshots of a run together with their time, so ParaView
loads the whole animation at once and its time slider shows the model time.

## First time in ParaView (5 minutes)

1. *File → Open*, pick e.g. `results/step-01/solution-2d.pvd`, click
   **Apply** in the *Properties* panel (left). Nothing appears until you apply.
2. In the toolbar, change the colouring from *Solid Color* to a field, e.g. **Phi**.
3. Press the green *Play* button (VCR controls at the top). Use *Rescale to
   data range over all timesteps* (the button with a clock and two arrows) so
   that the colours mean the same thing in every frame.
4. *Representation* (toolbar dropdown): **Surface With Edges** shows the mesh.
5. *File → Save Screenshot* for a picture, *File → Save Animation* for a movie
   (`.avi`/`.ogv` or a series of `.png` frames).
6. *File → Save State* stores everything you set up, so you can reload it later.

## Line plots

* **1d results** (`solution-1d.pvd`, …): select the reader, then
  *Filters → Data Analysis → Plot Data*. You get Φ against the coordinate,
  animated in time. Tick `Phi` and `Phi_exact` in *Series Parameters* to
  compare them.
* **Profile through a 2d result:** *Filters → Data Analysis → Plot Over Line*,
  set *Point1*/*Point2* (e.g. (1.5, 0, 0) and (1.5, 1, 0) for the step-1 slab).
* **Time history at one point:** select a point with *Probe Location* and then
  *Filters → Data Analysis → Plot Data Over Time*. (The CSV files written by
  each program are usually easier for this; see `scripts/make_figures.py`.)

## What to look at

| Step | File | Fields | Tips |
|---|---|---|---|
| 1 | `results/step-01/solution-2d.pvd` | `Phi`, `Phi_exact`, `error` | colour by `error`: it lives near the exposed top face early on |

## Scripted rendering (optional)

ParaView's Python shell (*View → Python Shell*) records your clicks as Python
when you use *Tools → Start Trace*. Do the steps above once with tracing on,
save the trace, and re-run it with `pvbatch trace.py` to produce identical
pictures for the report. Then every figure can be regenerated from the
command line.
