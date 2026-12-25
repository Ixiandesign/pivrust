# PIV with pivrust: a guide

PIV measures how far a pattern of particles moves between two images. The image is divided into **windows**; each window
gives one vector, the displacement at which it matches the second image best. This page is about getting good
vectors. Names in `code` are those of the settings file; the app shows the same settings with plain names.

## 1. Record

No setting repairs a bad recording. Aim for these numbers:

| What | Aim | Why |
| --- | --- | --- |
| Particle images | 2 to 4 px wide | Below 2 px, displacements drift towards whole pixels (peak locking) |
| Particles | about 10 in each of the smallest windows | With fewer than 7 that stay in view, wrong vectors appear ([validation](validation.md)) |
| Displacement | 5 to 10 px where the flow is fast | The error is a few hundredths of a pixel, whatever the displacement |
| Displacement | below a quarter of the first window | Otherwise too few particles appear in both windows |
| Out-of-plane motion | below a quarter of the light sheet | Particles that leave the sheet are lost |
| Change of velocity across a window | small against the particle image size | Strong gradients widen the correlation peak |

Record something of known length in the plane of the light sheet, and note the time between the two images.

`pivrust suggest a.tif b.tif` and **Suggest settings** in the app measure most of this in your images and say what to improve.

## 2. Prepare the images, only if needed

On clean images, filters add error. Use them against a visible fault:

| You see | Step |
| --- | --- |
| Walls, reflections or dirt that stand still | `background`: the minimum over all images of the series, subtracted |
| Light that varies over the image | `high_pass`, or `clahe` |
| A few very bright particles | `cap` |
| Particle images below 2 px | `blur` with 0.7 px. It halves the drift towards whole pixels; the total error stays about the same |
| Walls and bodies | a **mask**. Windows more than half masked stay empty |
| Dark particles on bright ground | `invert` |

## 3. Choose the settings

**Start with the suggested settings or the default** and change one thing at a time.

- **Windows.** The first pass must be four times as wide as the largest displacement; the last decides what you can
  see. Structures smaller than about twice the last window are damped, and with uniform windows, ones a little smaller than
  the window appear upside down. If there are not ten particles in the last window, make it larger.
- **Flat windows.** Where the flow changes fast in one direction only, as along a wall or across a shear zone, windows may
  be long and flat: `64x16:32x8` on the command line, `window = [64, 16]` in a settings file. They resolve the fast change
  and still hold enough particles.
- **Step.** Half the window (50 % overlap) is usual. A smaller step gives more vectors but not independent ones.
- **`weighting = "gaussian"`** resolves structures a third smaller, with more scatter in noisy images. Try it if the flow has details of
  about the size of the last window, such as fine turbulence: there the presets, which do not use it, [lose most](benchmarks.md#accuracy).
- **`fast`, `default`, `accurate`.** The presets differ in care, not in kind. `accurate` takes about four times as long as the default
  and pays off in noisy images, where it leaves far fewer wrong vectors.
- **Ensemble correlation** is for steady flows with few particles, as in micro-PIV: all pairs together give one field.
  It gives no turbulence statistics.
- **Optical flow** gives a vector at every pixel and suits clean images with small displacements. On most recordings
  correlation is more accurate.

## 4. Look at the vectors

Rejected vectors stay empty until you ask for a fill. That is on purpose: a filled-in value is a guess.

- **Why vectors are missing** stands in the summary, in the files under `reason` and in the app beside the vector. *No
  peak*: nothing to see there. *Correlation* or *peak ratio*: too few particles in common, so check light, pulse
  separation and window size. *Neighbours*: a wrong peak, or a structure too small for the grid.
- **Up to about 5 % rejected** is normal. Many more point to the recording or to windows that are too small.
- **Rejected vectors in clusters** mean a local cause: a reflection, a shadow, a strong gradient, a wall without a mask.
- **Good-looking vectors rejected** at the core of small vortices: raise `median_threshold`.
- **Vectors that prefer whole pixels**: look at the plot of v over u. Stripes at whole numbers are peak locking.
- **Statistics** of a series use measured vectors only, not filled ones.

Fill gaps only when the next step cannot do without, for example circulation around a loop. Smoothing hides errors and
structures alike.

## 5. How exact is it?

Each vector has a standard **uncertainty** from the correlation. It covers random error. It leaves out bias from
peak locking, from structures smaller than the window, from the scale, and from particles that lag behind the flow. On
real photographs of an air jet, the actual errors were two to three times the claimed ones
([validation](validation.md)). Treat it as a lower bound that shows *where* the field is worse.

Two checks that need no theory:

- Analyse again with windows of another size. What changes is not measured well.
- Record something that is known: a target moved by a micrometre screw, or the flow at rest.

Derivatives such as vorticity magnify scatter. The least-squares derivative halves it and blurs small vortices.

## 6. Keep a record

`pivrust run` and the app write `settings.toml` beside the results. With the images and the version of pivrust it
repeats the analysis exactly, so publish it with your data.
