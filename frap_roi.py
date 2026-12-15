"""
FRAP ROI measurement script for Fiji (Jython), for a folder of images.

Run from the Fiji Script Editor (language: Python). No image needs to be
open. Defaults are read from config_frap_roi.toml, kept in the same folder
as this script.

Workflow
--------
1. Settings dialog (defaults from the config, folders from the last run):
     - input folder with the images
     - output folder for the results
     - channel to measure (counted from 1)
     - tick: Unbleached ROI includes the bleached spot
     - tick: skip images already measured (their .csv exists)
2. For every image in the input folder with the config's file_extension
   (default .czi; sorted by name, subfolders are not searched):
   a. Opens it with Bio-Formats (first series, channels not split).
   b. Reads the time of every frame from the file's metadata. Frame 1 = 0 s.
      If there are no usable time stamps, the Time column is the frame
      number 1, 2, 3, ... The source and the intervals are written to the
      Log window.
   c. Auto-adjusts brightness/contrast (display only).
   d. Asks you to draw 3 ROIs, one at a time:
        1. Bleached   - the region hit by the bleach laser
        2. Unbleached - you draw the WHOLE NUCLEUS; depending on the tick it
                        is kept whole, or the Bleached ROI is cut out of it
        3. Background - a region outside the cell
      Each ROI dialog also has "Skip image" (go to the next image, nothing
      saved) and Cancel (stop the whole run).
   e. Measures the mean intensity of every ROI in every frame and saves:
        <image name>.csv             Time, Bleached, Unbleached, Background
        <image name>_ROIs.zip        the 3 ROIs
        <image name>_run_config.toml settings used for this image
   f. Closes the image and goes to the next one.
3. Writes a summary to the Log window.
"""

from ij import IJ, Prefs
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

# Keys under which Fiji remembers things between runs (IJ_Prefs.txt)
PREFS_CONFIG = "frap_roi.config_path"    # config location, if Fiji does not
                                         # tell the script its own folder
PREFS_INPUT = "frap_roi.input_dir"       # last input folder
PREFS_OUTPUT = "frap_roi.output_dir"     # last output folder

# Expected config keys and their types (see config_frap_roi.toml)
CONFIG_TYPES = {
    "file_extension": (str,),
    "channel": (int,),
    "include_bleached_spot": (bool,),
    "skip_done": (bool,),
    "saturated": (int, float),
    "interval_tolerance": (int, float),
}

# The 3 ROIs, in the order they are asked for and written to the CSV
# (the same order EasyFRAP expects: ROI1 bleached, ROI2 reference,
# ROI3 background). Each entry: (column name, hint shown in the dialog).
ROI_SPECS = [
    ("Bleached",   "the region that was bleached"),
    ("Unbleached", "outline the WHOLE NUCLEUS, including the bleached spot"),
    ("Background", "a background region outside the cell"),
]

# What the ROI dialogs return besides a ROI
SKIP = "skip"   # user chose "Skip image"
STOP = "stop"   # user chose Cancel: stop the run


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

    path = Prefs.get(PREFS_CONFIG, "")
    if path and os.path.isfile(path):
        return path

    od = OpenDialog("Locate " + CONFIG_NAME + " (in the frap_roi.py folder)")
    path = od.getPath()
    if path and os.path.isfile(path):
        Prefs.set(PREFS_CONFIG, path)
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
        return str(text[1:-1])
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
    # TOML strings: escape backslashes (Windows paths) and quotes
    return '"%s"' % str(value).replace("\\", "\\\\").replace('"', '\\"')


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
# Settings dialog and file list
# ---------------------------------------------------------------------------

def normalize_extension(ext):
    """'.CZI', 'czi', ' .czi ' -> '.czi'; '' stays '' (= every file)."""
    ext = ext.strip().lower()
    if ext and not ext.startswith("."):
        ext = "." + ext
    return ext


def ask_settings(config):
    """
    Settings dialog. Defaults come from the config; the folders from the
    last run. The file extension is not asked: it comes from the config.
    Returns a dict, or None if the user cancels.
    """
    input_dir = Prefs.get(PREFS_INPUT, "")
    output_dir = Prefs.get(PREFS_OUTPUT, "")
    channel = config["channel"]
    include_spot = config["include_bleached_spot"]
    skip_done = config["skip_done"]

    while True:
        gd = GenericDialog("FRAP ROI settings")
        gd.addDirectoryField("Input folder (images):", input_dir, 40)
        gd.addDirectoryField("Output folder (results):", output_dir, 40)
        gd.addNumericField("Channel to measure (1 = first):", channel, 0)
        gd.addCheckbox("Unbleached ROI includes the bleached spot",
                       include_spot)
        gd.addCheckbox("Skip images already measured (.csv exists)",
                       skip_done)
        gd.addMessage("Unbleached ticked:     whole nucleus\n"
                      "Unbleached unticked: nucleus minus the Bleached ROI\n"
                      "Images processed: *%s (file_extension in %s)"
                      % (normalize_extension(config["file_extension"])
                         or " (all files)", CONFIG_NAME))
        gd.showDialog()
        if gd.wasCanceled():
            return None

        input_dir = gd.getNextString().strip()
        output_dir = gd.getNextString().strip()
        number = gd.getNextNumber()
        include_spot = gd.getNextBoolean()
        skip_done = gd.getNextBoolean()

        # Check the answers; on a problem show it and reopen the dialog
        problem = None
        if not input_dir or not os.path.isdir(input_dir):
            problem = "The input folder does not exist:\n%s" % input_dir
        elif not output_dir:
            problem = "Please choose an output folder."
        elif not (number == number and number >= 1   # number == number: not NaN
                  and number == int(number)):
            problem = "The channel must be a whole number, 1 or more."
        if problem:
            IJ.showMessage("FRAP ROI settings", problem)
            continue

        if not os.path.isdir(output_dir):
            try:
                os.makedirs(output_dir)
            except OSError as e:
                IJ.showMessage("FRAP ROI settings",
                               "Cannot create the output folder:\n%s" % e)
                continue

        Prefs.set(PREFS_INPUT, input_dir)
        Prefs.set(PREFS_OUTPUT, output_dir)
        Prefs.savePreferences()
        return {
            "input_dir": input_dir,
            "output_dir": output_dir,
            "file_extension": normalize_extension(config["file_extension"]),
            "channel": int(number),
            "include_bleached_spot": include_spot,
            "skip_done": skip_done,
        }


def list_images(folder, extension):
    """
    Files in folder (not subfolders) ending with extension, sorted by name.
    Empty extension: every file except hidden ones and the script's own
    output (.csv, .zip, .toml).
    """
    own_output = (".csv", ".zip", ".toml")
    files = []
    for name in sorted(os.listdir(folder)):
        path = os.path.join(folder, name)
        if not os.path.isfile(path) or name.startswith("."):
            continue
        lower = name.lower()
        if extension:
            if lower.endswith(extension):
                files.append(path)
        elif not lower.endswith(own_output):
            files.append(path)
    return files


def output_name(path):
    """Base name for the output files: file name without its extension."""
    return os.path.splitext(os.path.basename(path))[0]


# ---------------------------------------------------------------------------
# Images
# ---------------------------------------------------------------------------

def open_image(path):
    """
    Open the first series of a file with Bio-Formats, channels not split.
    Returns (ImagePlus, None) or (None, reason).
    """
    try:
        import importlib
        from loci.plugins import BF
        # "in" is a Python keyword, so loci.plugins.in is imported by name
        ImporterOptions = importlib.import_module(
            "loci.plugins.in").ImporterOptions
    except (ImportError, AttributeError):
        imp = IJ.openImage(path)  # no Bio-Formats: plain ImageJ opener
        return (imp, None) if imp else (None, "Fiji cannot open this file")

    try:
        options = ImporterOptions()
        options.setId(path)
        options.setSplitChannels(False)
        options.setSplitFocalPlanes(False)
        options.setSplitTimepoints(False)
        options.setOpenAllSeries(False)
        options.setVirtual(False)
        options.setColorMode(ImporterOptions.COLOR_MODE_DEFAULT)
        imps = BF.openImagePlus(options)
    except (Exception, JavaException) as e:
        return None, "Bio-Formats could not open it: %s" % e

    if not imps:
        return None, "the file contains no image"
    for extra in imps[1:]:
        extra.close()
    return imps[0], None


def close_image(imp):
    """Close an image without the 'Save changes?' prompt."""
    imp.changes = False
    imp.close()


def get_rm():
    """Return the open ROI Manager, opening a new one if needed."""
    rm = RoiManager.getInstance()
    if rm is None:
        rm = RoiManager()
    rm.setVisible(True)
    return rm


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


def times_from_metadata(path, nframes, meta_channel, time_in_slices):
    """
    Read the time stamp (DeltaT) of every frame from the microscope file
    (first series, the one open_image opens).

    Parameters
    ----------
    path : str
        Microscope file (.czi, .lif, .nd2, ...).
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
    try:
        from loci.formats import ImageReader, MetadataTools
        from ome.units import UNITS
    except ImportError:
        return None, "Bio-Formats is not available"

    meta = MetadataTools.createOMEXMLMetadata()
    reader = ImageReader()
    reader.setMetadataStore(meta)
    series = 0
    try:
        try:
            reader.setId(path)
        except (Exception, JavaException) as e:
            return None, "Bio-Formats could not read the metadata: %s" % e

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


def get_times(path, nframes, meta_channel, time_in_slices):
    """
    Time of every frame: seconds from the metadata (frame 1 = 0), or the
    frame numbers 1, 2, 3, ... if the metadata has no usable time stamps.
    Returns (times, source_description, from_metadata).
    """
    times, reason = times_from_metadata(path, nframes, meta_channel,
                                        time_in_slices)
    if times is not None:
        return times, "metadata", True
    return ([float(n) for n in range(1, nframes + 1)],
            "frame numbers (%s)" % reason, False)


# ---------------------------------------------------------------------------
# ROIs
# ---------------------------------------------------------------------------

def draw_roi(imp, step, label, hint, progress):
    """
    Ask the user to draw one area ROI on imp.
    Returns a copy of the ROI, SKIP ("Skip image") or STOP (Cancel).
    Repeats until an area ROI is drawn.
    """
    n = len(ROI_SPECS)
    while True:
        imp.killRoi()  # start each step with an empty selection
        gd = NonBlockingGenericDialog("%s - ROI %d of %d: %s"
                                      % (progress, step, n, label))
        gd.addMessage(
            "Draw the %s ROI: %s.\n"
            "Use a rectangle, oval, polygon or freehand tool,\n"
            "then click OK.\n\n"
            "Skip image: go to the next image, nothing saved for this one.\n"
            "Cancel: stop the whole run." % (label.upper(), hint)
        )
        gd.enableYesNoCancel("OK", "Skip image")
        gd.showDialog()  # non-blocking: you can draw while it is open
        if gd.wasCanceled():
            return STOP
        if not gd.wasOKed():
            return SKIP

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

    include_spot True  -> nucleus + bleached spot (the whole nucleus)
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


def get_three_rois(imp, rm, include_spot, progress):
    """
    Ask for the 3 ROIs one by one: bleached, unbleached (from the nucleus
    outline, see make_unbleached), background.

    Returns the list of 3 ROIs, SKIP or STOP. The final ROIs are put in the
    (emptied) ROI Manager, named after ROI_SPECS, so the saved _ROIs.zip has
    the same names and order as the CSV.
    """
    rm.reset()
    rois = []
    for step, (label, hint) in enumerate(ROI_SPECS, 1):
        while True:
            roi = draw_roi(imp, step, label, hint, progress)
            if isinstance(roi, str):  # SKIP or STOP
                imp.killRoi()
                return roi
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
        roi.setName(label)
        rois.append(roi)
        rm.addRoi(roi)  # shows the finished ROIs while the next is drawn
    imp.killRoi()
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
        ROIs to measure.
    names : list of str
        Column name for each ROI, same order as rois.
    times : list of float
        Value of the Time column for each frame (see get_times).
    channel : int
        Channel to measure, counted from 1.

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
# One image
# ---------------------------------------------------------------------------

def process_image(path, settings, config, rm, progress):
    """
    Open, measure and save one image.
    Returns "done", SKIP, STOP or an error message (str starting "error").
    """
    name = output_name(path)
    output_dir = settings["output_dir"]
    channel = settings["channel"]
    include_spot = settings["include_bleached_spot"]

    imp, reason = open_image(path)
    if imp is None:
        return "error: cannot open (%s)" % reason

    try:
        if channel > imp.getNChannels():
            return "error: channel %d chosen, but the image has %d channel(s)" \
                % (channel, imp.getNChannels())

        imp.show()
        imp.setC(channel)

        # Time of every frame: metadata, or frame numbers if there is none
        nframes, time_in_slices = get_frame_count(imp)
        times, time_source, from_metadata = get_times(
            path, nframes, channel - 1, time_in_slices)
        if from_metadata:
            IJ.log("  time from metadata: %s" % describe_intervals(
                times, config["interval_tolerance"]))
        else:
            IJ.log("  no time in metadata, Time column = %s" % time_source)

        # Auto brightness/contrast: changes the display only
        imp.getProcessor().resetMinAndMax()
        IJ.run(imp, "Enhance Contrast", "saturated=%s" % config["saturated"])
        imp.updateAndDraw()

        # The 3 ROIs, or the user's skip / stop
        rois = get_three_rois(imp, rm, include_spot, progress)
        if isinstance(rois, str):  # SKIP or STOP
            rm.reset()
            return rois
        names = [label for label, hint in ROI_SPECS]

        # Measure and save: <name>.csv, <name>_ROIs.zip, <name>_run_config.toml
        data = measure_rois(imp, rois, names, times, channel=channel)
        data_path = os.path.join(output_dir, name + ".csv")
        data.save(data_path)

        rm.runCommand("Save", os.path.join(output_dir, name + "_ROIs.zip"))
        rm.reset()

        save_run_config(
            os.path.join(output_dir, name + "_run_config.toml"),
            [("image", path),
             ("channel", channel),
             ("include_bleached_spot", include_spot),
             ("saturated", config["saturated"]),
             ("time_source", time_source)])
        IJ.log("  saved %s" % data_path)
        return "done"
    finally:
        close_image(imp)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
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

    # Settings dialog: folders, extension, channel, ticks
    settings = ask_settings(config)
    if settings is None:
        IJ.log("FRAP ROI: canceled.")
        return

    files = list_images(settings["input_dir"], settings["file_extension"])
    if not files:
        IJ.error("No '%s' files in:\n%s"
                 % (settings["file_extension"] or "any", settings["input_dir"]))
        return

    IJ.log("FRAP ROI: %d image(s) in %s, channel %d, Unbleached %s the "
           "bleached spot" % (len(files), settings["input_dir"],
                              settings["channel"],
                              "includes" if settings["include_bleached_spot"]
                              else "excludes"))

    rm = get_rm()
    counts = {"done": 0, "already": 0, SKIP: 0, "error": 0}

    for i, path in enumerate(files, 1):
        progress = "Image %d/%d" % (i, len(files))
        name = output_name(path)
        IJ.log("%s: %s" % (progress, os.path.basename(path)))

        # Resume: skip images whose CSV is already in the output folder
        if settings["skip_done"] and os.path.isfile(
                os.path.join(settings["output_dir"], name + ".csv")):
            IJ.log("  already measured, skipped")
            counts["already"] += 1
            continue

        result = process_image(path, settings, config, rm, progress)
        if result == STOP:
            IJ.log("  run stopped by user")
            break
        if result == SKIP:
            IJ.log("  skipped by user, nothing saved")
            counts[SKIP] += 1
        elif result == "done":
            counts["done"] += 1
        else:
            IJ.log("  " + result)
            counts["error"] += 1

    summary = ("FRAP ROI finished: %d measured, %d already measured, "
               "%d skipped, %d could not be processed (of %d).\n"
               "Results in: %s" % (counts["done"], counts["already"],
                                   counts[SKIP], counts["error"], len(files),
                                   settings["output_dir"]))
    IJ.log(summary)
    IJ.showMessage("FRAP ROI", summary)


main()
