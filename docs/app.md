# The app, step by step

![The window of the app](images/app.png)

The settings are on the left, in the order in which they are applied. The images and vectors are in the middle, and the results
are on the right. Hold the pointer over a setting to see what it does.

## A first analysis

1. **Open your images.** Drop files or a folder on the window, or press **Open images…** (`Ctrl+O`). Under **Compare**, choose
   which images belong together: 1–2, 3–4 for double exposures or 1–2, 2–3 for a film. If you have no images yet, press
   **Try an example**.
2. **Get suggested settings.** Press **Suggest settings** in the *Analysis* section. The app measures the particles and
   displacements in the current pair and chooses the windows to match. Notes about the recording, if there are
   any, appear below the button.
3. **Analyse one pair.** Press **Analyse pair** (`Ctrl+Enter`). Black arrows were measured and orange arrows were filled in. An
   orange cross marks a rejected vector.
4. **Look at the result.** Under **Display**, choose what the colours show. Point at a vector to see its values, or the reason why
   it was rejected.
5. **Analyse the rest.** Change the settings and analyse again until you are happy with the pair, then press **Analyse all**.
6. **Save.** **Save results…** writes all fields and the settings to a folder. You can choose CSV, NumPy, MATLAB, ParaView, NetCDF,
   Tecplot, JSON and plots.

## Tools above the image

| Tool | Use |
| --- | --- |
| **Move** | Drag to move, scroll to zoom, double-click to see everything |
| **Region** | Drag a rectangle to analyse only that part |
| **Mask** | Click the corners of an area to leave out. `Enter` closes it, `Esc` cancels |
| **Straighten** | Click the four corners of a rectangle that was photographed at an angle |
| **Scale** | Drag along something of known length, then type the length |
| **Profile** | Drag a line to plot the values along it |
| **Reject** | Click a vector to remove it |

## Keys

| Key | What it does |
| --- | --- |
| `Ctrl+O` | Open images |
| `Ctrl+Enter` | Analyse the current pair |
| `←` `→` | Go to the previous or next pair |
| `Space` | Switch between the first and the second image. The particles should all move together |

## Units

Set the size of a pixel and the time between the images under **Units**, or measure the size with the Scale tool. Results, plots
and files then use your units. In images y points down. Tick **y points up** to turn both the axis and v around.

## From one pair to thousands

**Settings file → Save…** saves your settings to a file. The [command line](../crates/pivrust-cli/README.md) can then run the same
analysis on a whole folder of images:

```text
pivrust run images -c settings.toml -o results
```

The Windows installer and the `.deb` package include the command line. If you use the AppImage, download it separately from the
[releases page](https://github.com/Ixiandesign/pivrust/releases).
