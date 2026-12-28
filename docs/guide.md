# A guide to PIV with pivrust

PIV measures how far a pattern of particles moves between two images. The first image is divided into **windows**. Each window
gives one vector: the displacement at which it best matches the second image. This page explains how to get good vectors.
Names in `code` are the ones used in the settings file. The app has the same settings under plainer names.

## 1. Record

No setting can repair a bad recording, so this step matters most. Aim for these numbers:

| What | Aim for | Why |
| --- | --- | --- |
| Particle images | 2 to 4 px wide | Below 2 px, displacements drift towards whole pixels (peak locking) |
| Number of particles | about 10 in each of the smallest windows | If fewer than 7 stay in view, wrong vectors appear ([validation](validation.md)) |
| Displacement | 5 to 10 px where the flow is fast | The error is a few hundredths of a pixel whatever the displacement, so a larger displacement makes the relative error smaller |
| Largest displacement | below a quarter of the first window | Otherwise too few particles appear in both windows |
| Out-of-plane motion | below a quarter of the light sheet thickness | Particles that leave the sheet are lost |
| Change of displacement across a window | small compared with the particle image size | Strong gradients widen the correlation peak |

Also photograph something of known length in the plane of the light sheet, and write down the time between the two images.

`pivrust suggest a.tif b.tif`, or **Suggest settings** in the app, measures most of this in your images and tells you what to
improve.

## 2. Prepare the images if needed

Filters add error to clean images, so use them only to fix a problem that you can see:

| You see | Use |
| --- | --- |
| Walls, reflections or dirt that do not move | `background`, which subtracts the minimum over all images of the series |
| Uneven light | `high_pass`, or `clahe` |
| A few very bright particles | `cap` |
| Particle images smaller than 2 px | `blur` with 0.7 px. This halves the drift towards whole pixels, but the total error stays about the same |
| Walls and solid bodies | A **mask**. Windows that are more than half masked stay empty |
| Dark particles on a bright background | `invert` |

## 3. Choose the settings

**Start with the suggested settings or the default**, and change one thing at a time.

- **Windows.** In the first pass, make the windows at least four times as wide as the largest displacement. The windows of the last
  pass decide how much detail you can see. Structures smaller than about twice the last window come out too weak. With uniform
  windows, structures a little smaller than the window even appear upside down. If the last window holds fewer than ten particles,
  make it larger.
- **Flat windows.** If the flow changes quickly in one direction only, as it does near a wall or across a shear zone, try long, flat
  windows. Write `64x16:32x8` on the command line or `window = [64, 16]` in a settings file. They resolve the fast change and still
  hold enough particles.
- **Step.** Half a window (50 % overlap) is usual. A smaller step gives more vectors, but they are not independent.
- **Window weights.** `weighting = "gaussian"` resolves structures a third smaller, at the cost of more scatter in noisy images. Try
  it if the flow has details about as small as the last window, such as fine turbulence. The presets do not use it, and this is
  where they [do worst](benchmarks.md#accuracy).
- **Presets.** `fast`, `default` and `accurate` use the same method with increasing effort. `accurate` takes about four times as long
  as `default`. It is worth the time for noisy images, where it leaves far fewer wrong vectors.
- **Ensemble correlation** combines all pairs into one field. It is meant for steady flows with few particles, as in micro-PIV. It
  gives no turbulence statistics.
- **Optical flow** gives a vector at every pixel and suits clean images with small displacements. Correlation is more accurate for
  most recordings.

## 4. Look at the vectors

Rejected vectors stay empty unless you ask for them to be filled, because a filled-in value is only a guess.

- **Why is a vector missing?** The summary, the `reason` column of the files and the app all tell you. *No peak* means that there was
  nothing to see. *Correlation* and *peak ratio* mean that the two windows had too few particles in common, so check the light, the
  time between the images and the window size. *Neighbours* means a wrong peak, or a structure too small for the grid.
- **How many are normal?** Up to about 5 % rejected vectors is normal. If there are many more, the recording has a problem or the
  windows are too small.
- **Are they in clusters?** Then look for a local cause, such as a reflection, a shadow, a strong gradient or a wall without a mask.
- **Are good vectors rejected** in the cores of small vortices? Raise `median_threshold`.
- **Do displacements prefer whole pixels?** Check the plot of v over u. Stripes at whole numbers are a sign of peak locking.

The statistics of a series use measured vectors only and ignore filled ones.

Fill gaps only if the next step needs a complete field, such as the circulation around a loop. Be careful with smoothing, which
hides real structures as well as errors.

## 5. Judge the accuracy

Each vector has a standard **uncertainty**, estimated from the correlation. It covers random error only. It does not include bias
from peak locking, from structures smaller than the window, from a wrong scale, or from particles that lag behind the flow. On
photographs of an air jet, the actual errors were two to three times larger than the reported uncertainty
([validation](validation.md)). Treat it as a lower limit, and use it to see *where* the field is less reliable.

Two simple checks tell you more:

- Analyse the images again with a different window size. If something changes, it was not measured well.
- Record something that you know, such as a target moved by a micrometre screw or the fluid at rest.

Derivatives such as vorticity amplify scatter. The least-squares derivative more than halves the scatter but blurs small vortices.

## 6. Keep a record

`pivrust run` and the app save `settings.toml` with the results. Anyone who has this file, the images and the same version of
pivrust can repeat your analysis exactly, so publish it with your data.
