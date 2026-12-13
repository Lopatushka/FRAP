"""
FRAP ROI measurement script for Fiji (Jython).

Run from the Fiji Script Editor (language: Python) with a FRAP time series
open. Bio-Formats "split channels" imports are supported.

Defaults are read from config_frap_roi.toml, kept in the same folder as this
script.

Workflow
--------
1. Settings dialog:
     - channel to measure (counted from 1; default from the config)
     - tick: Unbleached ROI includes the bleached spot (default from config)
2. Keeps the chosen channel. For split windows ("name - C=0", "name - C=1",
   ...) channel N is the window "C=N-1"; the other channels of that file are
   closed. Images of other files stay open.
3. Reads the time of every frame from the original microscope file's
   metadata (Bio-Formats). Frame 1 = 0 s. If there are no usable time stamps,
   the Time column is the frame number 1, 2, 3, ... The source and the
   intervals found are written to the Log window.
4. Auto-adjusts brightness/contrast (display only, pixel values unchanged).
5. Asks you to draw 3 ROIs, one at a time, in this order:
     1. Bleached   - the region hit by the bleach laser
     2. Unbleached - you draw the WHOLE NUCLEUS; depending on the tick it is
                     kept whole, or the Bleached ROI is cut out of it
     3. Background - a region outside the cell
   If the ROI Manager already holds exactly 3 ROIs (e.g. loaded from a saved
   _ROIs.zip), you can reuse them; they are taken in ROI Manager order and
   the 2nd one is adjusted the same way (spot added back or cut out).
6. Asks for an output folder.
7. Measures the mean intensity of every ROI in every time frame.
8. Saves, in the output folder:
     <image name>.csv             Time, Bleached, Unbleached, Background
     <image name>_ROIs.zip        the 3 ROIs
     <image name>_run_config.toml settings used for this image
   then clears the ROI Manager and closes the image.
"""

from ij import IJ, WindowManager, Prefs
from ij.plugin.frame import RoiManager
from ij.measure import ResultsTable
from ij.measure import Measurements
from ij.gui import GenericDialog, NonBlockingGenericDialog, ShapeRoi
from ij.io import OpenDialog
from java.lang import Exception as JavaException
import os

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

# Config file, kept next to this script
CONFIG_NAME = "config_frap_roi.toml"

# Where the config path is remembered if Fiji does not tell the script its
# own location (saved in Fiji's IJ_Prefs.txt)
CONFIG_PREFS_KEY = "frap_roi.config_path"

# Expected config keys and their types (see config_frap_roi.toml)
CONFIG_TYPES = {
    "channel": (int,),
    "include_bleached_spot": (bool,),
    "saturated": (int, float),
    "interval_tolerance": (int, float),
}

# Text Bio-Formats puts between the file name and the channel index (from 0)
SPLIT_MARK = " - C="

# The 3 ROIs, in the order they are asked for and written to the CSV
# (the same order EasyFRAP expects: ROI1 bleached, ROI2 reference,
# ROI3 background). Each entry: (column name, hint shown in the dialog).
ROI_SPECS = [
    ("Bleached",   "the region that was bleached"),
    ("Unbleached", "outline the WHOLE NUCLEUS, including the bleached spot"),
    ("Background", "a background region outside the cell"),
]


# ---------------------------------------------------------------------------
# Config file
# ---------------------------------------------------------------------------

def find_config():
    """
    Path of config_frap_roi.toml next to this script, or None.

    Fiji does not always tell a script where it is stored. Then the path
    remembered from an earlier run is used, or the user is asked to pick
    the file once (the choice is remembered).
    """
    try:
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            CONFIG_NAME)
        if os.path.isfile(path):
            return path
    except NameError:
        pass  # __file__ not defined in this Fiji run

    path = Prefs.get(CONFIG_PREFS_KEY, "")
    if path and os.path.isfile(path):
        return path

    od = OpenDialog("Locate " + CONFIG_NAME + " (in the frap_roi.py folder)")
    path = od.getPath()
    if path and os.path.isfile(path):
        Prefs.set(CONFIG_PREFS_KEY, path)
        Prefs.savePreferences()
        return path
    return None


def strip_comment(line):
    """Remove a # comment from a TOML line, ignoring # inside quotes."""
    in_quotes = False
    for i, ch in enumerate(line):
        if ch == '"':
            in_quotes = not in_quotes
        elif ch == "#" and not in_quotes:
            return line[:i]
    return line


def parse_value(text):
    """Convert a TOML value (bool, int, float or "string") to Python."""
    if text == "true":
        return True
    if text == "false":
        return False
    if len(text) >= 2 and text[0] == '"' and text[-1] == '"':
        return text[1:-1]
    try:
        return int(text)
    except ValueError:
        return float(text)  # raises ValueError if not a number either


def load_config(path):
    """
    Read the config file and check it has exactly the expected keys, with
    valid values. Only flat 'key = value' lines are supported (Fiji's
    Python 2 has no TOML library). Raises ValueError with the problem.
    """
    config = {}
    f = open(path)
    try:
        for lineno, raw in enumerate(f, 1):
            line = strip_comment(raw).strip()
            if not line:
                continue
            if "=" not in line:
                raise ValueError("%s, line %d: expected 'key = value'"
                                 % (path, lineno))
            key, value = [part.strip() for part in line.split("=", 1)]
            try:
                config[key] = parse_value(value)
            except ValueError:
                raise ValueError("%s, line %d: cannot read value '%s'"
                                 % (path, lineno, value))
    finally:
        f.close()

    missing = sorted(set(CONFIG_TYPES) - set(config))
    unknown = sorted(set(config) - set(CONFIG_TYPES))
    if missing or unknown:
        raise ValueError("%s: missing keys %s, unknown keys %s"
                         % (path, missing, unknown))

    for key, types in CONFIG_TYPES.items():
        value = config[key]
        # bool is a subclass of int: reject true/false for numeric keys
        if not isinstance(value, types) or \
                (bool not in types and isinstance(value, bool)):
            raise ValueError("%s: '%s' has invalid value %r"
                             % (path, key, value))

    if config["channel"] < 1:
        raise ValueError("%s: channel must be >= 1 (1 = first channel)" % path)
    if not 0 <= config["saturated"] < 100:
        raise ValueError("%s: saturated must be between 0 and 100" % path)
    if config["interval_tolerance"] <= 0:
        raise ValueError("%s: interval_tolerance must be > 0" % path)
    return config


def toml_value(value):
    """Python value -> TOML text."""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float)):
        return repr(value)
    return '"%s"' % str(value).replace('"', "'")


def save_run_config(path, values):
    """Write the settings used for one image as a small TOML file."""
    f = open(path, "w")
    try:
        f.write("# Settings used by frap_roi.py for this image\n")
        for key, value in values:
            f.write("%s = %s\n" % (key, toml_value(value)))
    finally:
        f.close()


# ---------------------------------------------------------------------------
# Dialogs and images
# ---------------------------------------------------------------------------

def ask_settings(config):
    """
    First dialog: channel to measure and the 'include bleached spot' tick,
    with defaults from the config. Returns (channel, include_spot), or
    (None, None) if the user cancels.
    """
    while True:
        gd = GenericDialog("FRAP ROI settings")
        gd.addNumericField("Channel to measure (1 = first):",
                           config["channel"], 0)
        gd.addCheckbox("Unbleached ROI includes the bleached spot",
                       config["include_bleached_spot"])
        gd.addMessage("ticked:     Unbleached = whole nucleus\n"
                      "unticked: Unbleached = nucleus minus the Bleached ROI")
        gd.showDialog()
        if gd.wasCanceled():
            return None, None

        number = gd.getNextNumber()
        include_spot = gd.getNextBoolean()
        if number == number and number >= 1 and number == int(number):
            return int(number), include_spot  # number == number: not NaN
        IJ.showMessage("Invalid channel",
                       "The channel must be a whole number, 1 or more.")


def get_rm():
    """Return the open ROI Manager, opening a new one if needed."""
    rm = RoiManager.getInstance()
    if rm is None:
        rm = RoiManager()
    rm.setVisible(True)
    return rm


def safe_name(title):
    """
    Turn an image title into a base name for the output files.

    "cell_1.5h.czi - C=1" -> "cell_1.5h"
    Only the channel suffix and the last extension are removed, so dots
    inside the name are kept.
    """
    base = title.split(SPLIT_MARK)[0].strip()
    root, ext = os.path.splitext(base)
    return root if ext else base


def close_image(imp):
    """Close an image without the 'Save changes?' prompt."""
    imp.changes = False
    imp.close()


def select_channel_image(imp, channel):
    """
    Find the image and channel to measure.

    channel is counted from 1 (1 = first channel of the file).
    - Split-channel image ("name - C=0", "name - C=1", ...): keeps the
      window "name - C=<channel-1>", closes the other channels of the same
      file, and measures channel 1 of that window. Images from other files
      stay open.
    - Not split: measures channel `channel` of the image itself.

    Returns (image, channel_in_image, None), or (None, None, error_message).
    """
    title = imp.getTitle()

    if SPLIT_MARK not in title:
        n = imp.getNChannels()
        if channel > n:
            return None, None, ("Channel %d was chosen, but '%s' has only %d "
                                "channel(s)." % (channel, title, n))
        return imp, channel, None

    prefix = title.rsplit(SPLIT_MARK, 1)[0]
    wanted = str(channel - 1)  # Bio-Formats counts split channels from 0
    target = None
    siblings = []
    for img_id in WindowManager.getIDList() or []:
        other = WindowManager.getImage(img_id)
        other_title = other.getTitle()
        if SPLIT_MARK not in other_title:
            continue
        other_prefix, other_tag = other_title.rsplit(SPLIT_MARK, 1)
        if other_prefix != prefix:
            continue  # a channel of a different file: leave it alone
        if other_tag.strip() == wanted:
            target = other
        else:
            siblings.append(other)

    if target is None:
        return None, None, ("Channel %d is the window '%s%s%s', which is not "
                            "open." % (channel, prefix, SPLIT_MARK, wanted))

    for other in siblings:
        close_image(other)
    return target, 1, None


# ---------------------------------------------------------------------------
# Frame times
# ---------------------------------------------------------------------------

def get_frame_count(imp):
    """
    Return (number_of_time_points, time_in_slices).
    time_in_slices is True when the stack has 1 frame but several Z slices,
    i.e. the time series was stored as Z.
    """
    nframes = imp.getNFrames()
    if nframes == 1 and imp.getNSlices() > 1:
        return imp.getNSlices(), True
    return nframes, False


def original_file_path(imp):
    """
    Path of the microscope file the image was opened from, or None.
    Uses the file info Bio-Formats stores with the image; if that is
    missing, asks the user to pick the file (Cancel = no metadata).
    """
    fi = imp.getOriginalFileInfo()
    if fi is not None and fi.directory and fi.fileName:
        path = os.path.join(fi.directory, fi.fileName)
        if os.path.isfile(path):
            return path
    od = OpenDialog("Original microscope file of: " + imp.getTitle() +
                    " (Cancel = time as frame numbers)")
    return od.getPath()  # None if canceled


def pick_series(reader, meta, title, nframes, time_in_slices):
    """
    Index of the series (image) in a multi-image file that matches the open
    image: same number of time points, and preferably a name that appears in
    the window title. Returns None if no series has nframes time points.
    """
    matches = []
    for s in range(reader.getSeriesCount()):
        reader.setSeries(s)
        size = reader.getSizeZ() if time_in_slices else reader.getSizeT()
        if size == nframes:
            matches.append(s)
    if not matches:
        return None
    for s in matches:
        name = meta.getImageName(s)
        if name and name in title:
            return s
    return matches[0]


def times_from_metadata(path, title, nframes, meta_channel, time_in_slices):
    """
    Read the time stamp (DeltaT) of every frame from the microscope file.

    Parameters
    ----------
    path : str
        Original microscope file (.czi, .lif, .nd2, ...).
    title : str
        Window title, used to pick the right series in multi-image files.
    nframes : int
        Number of time points in the open image.
    meta_channel : int
        Channel index in the file (from 0) whose time stamps are used.
        Falls back to another channel if that one has none.
    time_in_slices : bool
        True if time is stored as Z in the open image.

    Returns
    -------
    (times, None) with times in seconds, frame 1 = 0, or
    (None, reason) if the time stamps cannot be used.
    """
    # Bio-Formats ships with Fiji; imported here so a missing Bio-Formats
    # only disables the metadata times.
    try:
        from loci.formats import ImageReader, MetadataTools
        from ome.units import UNITS
    except ImportError:
        return None, "Bio-Formats is not available"

    meta = MetadataTools.createOMEXMLMetadata()
    reader = ImageReader()
    reader.setMetadataStore(meta)
    try:
        try:
            reader.setId(path)
        except (Exception, JavaException) as e:
            return None, "Bio-Formats could not read the file: %s" % e

        series = pick_series(reader, meta, title, nframes, time_in_slices)
        if series is None:
            return None, ("no image in the file has %d time points"
                          % nframes)

        # Collect DeltaT per time point, for Z=0 (or T=0 if time is in Z)
        by_channel = {}  # channel -> {time index: seconds}
        for i in range(meta.getPlaneCount(series)):
            delta = meta.getPlaneDeltaT(series, i)
            if delta is None:
                continue
            c = meta.getPlaneTheC(series, i).getValue()
            z = meta.getPlaneTheZ(series, i).getValue()
            t = meta.getPlaneTheT(series, i).getValue()
            index, other = (z, t) if time_in_slices else (t, z)
            if other != 0:
                continue
            try:
                seconds = float(delta.value(UNITS.SECOND))
            except (Exception, JavaException):
                continue
            by_channel.setdefault(c, {})[index] = seconds
    finally:
        reader.close()

    if not by_channel:
        return None, "the file has no time stamps for its frames"
    stamps = by_channel.get(meta_channel) or by_channel.get(0) \
        or list(by_channel.values())[0]

    missing = [i + 1 for i in range(nframes) if i not in stamps]
    if missing:
        return None, ("%d of %d frames have no time stamp (first: frame %d)"
                      % (len(missing), nframes, missing[0]))

    raw = [stamps[i] for i in range(nframes)]
    for k in range(1, nframes):
        if raw[k] < raw[k - 1]:
            return None, "time stamps go backwards at frame %d" % (k + 1)
    return [t - raw[0] for t in raw], None


def describe_intervals(times, tolerance):
    """
    Summarise frame intervals, e.g.
    "frames 1-36 every 0.659 s; frames 36-85 every 5.000 s".
    Consecutive gaps within `tolerance` (fraction) of each other form one
    block.
    """
    if len(times) < 2:
        return "single frame"
    gaps = [b - a for a, b in zip(times, times[1:])]
    blocks = []  # [first gap index, last gap index, sum of gaps]
    for i, g in enumerate(gaps):
        if blocks:
            first, last, total = blocks[-1]
            mean = total / (last - first + 1)
            if abs(g - mean) <= tolerance * max(mean, 1e-9):
                blocks[-1] = [first, i, total + g]
                continue
        blocks.append([i, i, g])
    # gap i lies between frame i+1 and frame i+2 (1-based)
    return "; ".join(
        "frames %d-%d every %.3f s" % (first + 1, last + 2,
                                         total / (last - first + 1))
        for first, last, total in blocks)


def get_times(imp, nframes, meta_channel, time_in_slices):
    """
    Time of every frame: seconds from the metadata (frame 1 = 0), or the
    frame numbers 1, 2, 3, ... if the metadata has no usable time stamps.
    Returns (times, source_description, from_metadata).
    """
    path = original_file_path(imp)
    if not path:
        reason = "no original file selected"
    else:
        times, reason = times_from_metadata(
            path, imp.getTitle(), nframes, meta_channel, time_in_slices)
        if times is not None:
            return times, "metadata of " + os.path.basename(path), True
    return ([float(n) for n in range(1, nframes + 1)],
            "frame numbers (%s)" % reason, False)


# ---------------------------------------------------------------------------
# ROIs
# ---------------------------------------------------------------------------

def ask_yes_no(title, message, yes_label, no_label):
    """
    Show a non-blocking Yes/No/Cancel dialog.
    Returns True (yes), False (no) or None (cancel).
    """
    gd = NonBlockingGenericDialog(title)
    gd.addMessage(message)
    gd.enableYesNoCancel(yes_label, no_label)
    gd.showDialog()
    if gd.wasCanceled():
        return None
    return gd.wasOKed()


def draw_roi(imp, step, label, hint):
    """
    Ask the user to draw one area ROI on imp and return a copy of it.
    Repeats until an area ROI is drawn. Returns None if the user cancels.
    """
    n = len(ROI_SPECS)
    while True:
        imp.killRoi()  # start each step with an empty selection
        gd = NonBlockingGenericDialog("ROI %d of %d: %s" % (step, n, label))
        gd.addMessage(
            "Draw the %s ROI: %s.\n"
            "Use a rectangle, oval, polygon or freehand tool,\n"
            "then click OK." % (label.upper(), hint)
        )
        gd.showDialog()  # non-blocking: you can draw while it is open
        if gd.wasCanceled():
            return None

        roi = imp.getRoi()
        if roi is not None and roi.isArea():
            roi = roi.clone()  # keep it safe from the next killRoi()
            roi.setName(label)
            return roi
        IJ.showMessage("No ROI drawn",
                       "Please draw an area ROI on the image before clicking OK.")


def pixel_count(roi):
    """Number of pixels inside a ROI (0 if the ROI is empty)."""
    try:
        return len(roi.getContainedPoints())
    except (Exception, JavaException):
        return 0


def make_unbleached(nucleus, bleached, include_spot):
    """
    Build the Unbleached ROI from the nucleus outline and the bleached ROI.

    include_spot True  -> nucleus + bleached spot (the whole nucleus; also
                          restores the spot in a nucleus saved without it)
    include_spot False -> nucleus minus the bleached spot

    Returns None if the two ROIs do not overlap, or if nothing is left after
    cutting out the spot.

    ShapeRoi's 'and'/'or'/'not' are Python keywords, hence getattr. They
    change the ShapeRoi they are called on, so fresh copies are used.
    """
    def shape(roi):
        return ShapeRoi(roi.clone())

    overlap = getattr(shape(nucleus), "and")(shape(bleached))
    if pixel_count(overlap) == 0:
        return None
    if include_spot:
        return getattr(shape(nucleus), "or")(shape(bleached))
    rest = getattr(shape(nucleus), "not")(shape(bleached))
    if pixel_count(rest) == 0:
        return None
    return rest


def get_three_rois(imp, rm, include_spot):
    """
    Return the 3 ROIs [bleached, unbleached, background], or None if the
    user cancels.

    The unbleached ROI is built from the nucleus the user outlines, with the
    bleached spot included or cut out (include_spot, see make_unbleached).
    The final ROIs are put in the ROI Manager, named after ROI_SPECS, so the
    saved _ROIs.zip has the same names and order as the CSV.
    """
    labels = [label for label, hint in ROI_SPECS]
    existing = rm.getRoisAsArray()
    count = 0 if existing is None else len(existing)
    rois = None

    if count == len(ROI_SPECS):
        answer = ask_yes_no(
            "Use ROIs from ROI Manager?",
            "The ROI Manager already has %d ROIs.\n"
            "Use them in this order?\n  %s\n"
            "(the 2nd one %s)\n\n"
            "'Draw new' clears the ROI Manager." % (count, "\n  ".join(
                "%d. %s" % (i + 1, l) for i, l in enumerate(labels)),
                "gets the bleached spot added" if include_spot
                else "gets the bleached spot cut out"),
            "Use them", "Draw new")
        if answer is None:
            return None
        if answer:
            bleached, nucleus, background = [r.clone() for r in existing]
            unbleached = make_unbleached(nucleus, bleached, include_spot)
            if unbleached is None:
                IJ.error("ROI 2 does not overlap the bleached ROI (ROI 1)"
                         "%s.\n" % ("" if include_spot
                                     else ", or lies entirely inside it") +
                         "Check the ROI order in the ROI Manager.")
                return None
            rois = [bleached, unbleached, background]

    elif count > 0:
        answer = ask_yes_no(
            "Clear ROI Manager?",
            "The ROI Manager has %d ROI(s), but this script needs exactly %d.\n"
            "Clear it and draw the ROIs one by one?" % (count, len(ROI_SPECS)),
            "Clear and draw", "Stop")
        if not answer:
            return None

    if rois is None:
        # Draw the ROIs one by one
        rois = []
        for step, (label, hint) in enumerate(ROI_SPECS, 1):
            while True:
                roi = draw_roi(imp, step, label, hint)
                if roi is None:
                    return None
                if step != 2:
                    break
                # Step 2: the user outlined the nucleus; add or cut the spot
                roi = make_unbleached(roi, rois[0], include_spot)
                if roi is not None:
                    break
                IJ.showMessage(
                    "Nucleus ROI does not fit",
                    "The nucleus ROI must contain the bleached ROI%s.\n"
                    "Please draw the whole nucleus again."
                    % ("" if include_spot else " and be larger than it"))
            rois.append(roi)

    # Name the ROIs and put exactly these 3 in the ROI Manager
    imp.killRoi()
    rm.reset()
    for roi, label in zip(rois, labels):
        roi.setName(label)
        rm.addRoi(roi)
    return rois


# ---------------------------------------------------------------------------
# Measurement
# ---------------------------------------------------------------------------

def measure_rois(imp, rois, names, times, channel=1):
    """
    Measure the mean intensity of each ROI in every time frame.

    Parameters
    ----------
    imp : ImagePlus
        Time series to measure. Only Z slice 1 is measured. If the stack
        has no frames but several slices (time stored as Z), the slices are
        treated as time points.
    rois : list of Roi
        ROIs to measure, e.g. from the ROI Manager.
    names : list of str
        Column name for each ROI, same order as rois.
    times : list of float
        Value of the Time column for each frame (see get_times).
    channel : int
        Channel of imp to measure, counted from 1.

    Returns
    -------
    ResultsTable with a "Time" column and one column per ROI, in the
    order of rois.
    """
    nframes, time_in_slices = get_frame_count(imp)
    rt = ResultsTable()

    for n in range(1, nframes + 1):
        # setPosition(channel, slice, frame)
        if time_in_slices:
            imp.setPosition(channel, n, 1)
        else:
            imp.setPosition(channel, 1, n)

        rt.incrementCounter()
        rt.addValue("Time", times[n - 1])

        for roi, name in zip(rois, names):
            imp.setRoi(roi)
            # imp.getStatistics uses the ROI's shape (mask), so oval and
            # freehand ROIs are measured exactly, not as their bounding box.
            stats = imp.getStatistics(Measurements.MEAN)
            rt.addValue(name, stats.mean)

    imp.killRoi()
    return rt


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    # Active image. WindowManager returns None if nothing is open
    # (IJ.getImage() would abort with its own message instead).
    imp = WindowManager.getCurrentImage()
    if imp is None:
        IJ.error("No image open.")
        return

    # Defaults from the config file next to this script
    config_path = find_config()
    if config_path is None:
        IJ.error("Config file %s not found. Stopping." % CONFIG_NAME)
        return
    try:
        config = load_config(config_path)
    except (ValueError, IOError) as e:
        IJ.error("Config file problem", str(e))
        return

    # First dialog: channel and 'include bleached spot' tick
    channel_file, include_spot = ask_settings(config)
    if channel_file is None:
        IJ.log("FRAP ROI: canceled, nothing saved.")
        return

    # Output files are named after the file, without channel suffix/extension
    safe_title = safe_name(imp.getTitle())

    # Keep only the channel to measure
    imp, channel, error = select_channel_image(imp, channel_file)
    if imp is None:
        IJ.error(error)
        return
    imp.getWindow().toFront()

    # Time of every frame: metadata, or frame numbers if there is none
    nframes, time_in_slices = get_frame_count(imp)
    times, time_source, from_metadata = get_times(
        imp, nframes, channel_file - 1, time_in_slices)
    if from_metadata:
        IJ.log("%s - time from %s: %s" % (
            imp.getTitle(), time_source,
            describe_intervals(times, config["interval_tolerance"])))
    else:
        IJ.log("%s - no time in metadata, Time column = %s"
               % (imp.getTitle(), time_source))

    # Auto brightness/contrast: changes the display only, not pixel values
    imp.setC(channel)
    imp.getProcessor().resetMinAndMax()
    IJ.run(imp, "Enhance Contrast", "saturated=%s" % config["saturated"])
    imp.updateAndDraw()

    # The 3 ROIs: bleached, unbleached, background (asked one by one)
    rm = get_rm()
    rois = get_three_rois(imp, rm, include_spot)
    if rois is None:
        IJ.log("FRAP ROI: canceled, nothing saved.")
        return
    names = [label for label, hint in ROI_SPECS]

    # Where to save the results
    output_dir = IJ.getDirectory("Choose a directory to save data")
    if output_dir is None:
        IJ.error("No output directory selected!")
        return

    # Mean intensity over time for every ROI
    data = measure_rois(imp, rois, names, times, channel=channel)

    # Save results: <name>.csv
    data_path = os.path.join(output_dir, safe_title + ".csv")
    data.save(data_path)

    # Save ROIs: <name>_ROIs.zip, then empty the ROI Manager for the next image
    zip_path = os.path.join(output_dir, safe_title + "_ROIs.zip")
    rm.runCommand("Save", zip_path)
    rm.reset()

    # Save the settings used: <name>_run_config.toml
    save_run_config(
        os.path.join(output_dir, safe_title + "_run_config.toml"),
        [("image", imp.getTitle()),
         ("channel", channel_file),
         ("include_bleached_spot", include_spot),
         ("saturated", config["saturated"]),
         ("interval_tolerance", config["interval_tolerance"]),
         ("time_source", time_source)])

    IJ.log("Saved %s, %s and the run config (channel %d, Unbleached %s "
           "the bleached spot)" % (data_path, zip_path, channel_file,
                                   "includes" if include_spot else "excludes"))
    close_image(imp)


main()
