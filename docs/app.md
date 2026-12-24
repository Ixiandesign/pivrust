# The app, step by step

![The window of the app](images/app.png)

Settings are on the left, in the order of the work. Images and vectors are in the middle, results on the right. Point at any
setting for an explanation.

## A first analysis

1. **Open images.** Drop files or a folder on the window, or press **Open images…** (`Ctrl+O`). **Compare** says which belong
   together: 1–2, 3–4 for double exposures, 1–2, 2–3 for a film. Without images, press **Try an example**.
2. **Suggest settings** (in *Analysis*) measures the particles and displacements in the current pair and chooses windows. Read
   the notes it leaves at the bottom of the window.
3. **Analyse pair** (`Ctrl+Enter`). Black arrows are measured, orange ones filled in, orange crosses rejected.
4. Look at the result. Choose what the colours show under **Display**; point at a vector for its numbers, or for the reason
   why it was rejected.
5. Change settings if needed and analyse again. Then press **Analyse all**.
6. **Save results…** writes all fields and the settings into a folder: CSV, NumPy, MATLAB, ParaView, NetCDF, Tecplot, JSON and plots.

## Tools above the image

| Tool | Use |
| --- | --- |
| **Move** | Drag to move, scroll to zoom, double-click to see everything |
| **Region** | Drag a rectangle; only this part is analysed |
| **Mask** | Click the corners of an area to leave out, `Enter` closes it, `Esc` gives up |
| **Straighten** | Click the four corners of a rectangle that was photographed at an angle |
| **Scale** | Drag along something of known length, then type the length |
| **Profile** | Drag a line to plot the values along it |
| **Reject** | Click a vector to throw it out |

## Keys

| Key | |
| --- | --- |
| `Ctrl+O` | Open images |
| `Ctrl+Enter` | Analyse the current pair |
| `←` `→` | Previous and next pair |
| `Space` | Switch between the first and the second image; particles should jump together |

## Units

Under **Units**, or with the Scale tool, set the size of a pixel and the time between the images. Results, plots and files then
use your units. In images y points down; **y points up** turns both the axis and v around.

## From one pair to thousands

**Settings file → Save** writes the recipe. On the command line, which is installed with the app,

```text
pivrust run images -c settings.toml -o results
```

does the same analysis without a window.
