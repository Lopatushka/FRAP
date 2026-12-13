"""
FRAP ROI measurement script for Fiji (Jython).

Run from the Fiji Script Editor (language: Python) with a FRAP time series
open. Bio-Formats "split channels" imports are supported: the script keeps the
channel window named "... - C=1" and closes the other channels of that file.

Workflow
--------
1. Picks the channel to measure (see CHANNEL_TAG / MEASURE_CHANNEL below).
2. Reads the time of every frame from the original microscope file's
   metadata (see TIME_SOURCE). If the file has no time stamps, it offers to
   use the TIME_FACTORS rules instead. The intervals found are written to
   the Log window so you can check them.
3. Auto-adjusts brightness/contrast (display only, pixel values unchanged).
4. Asks you to draw 3 ROIs, one at a time, in this order:
     1. Bleached   - the region hit by the bleach laser
     2. Unbleached - you draw the WHOLE NUCLEUS. A dialog first asks whether
                     the bleached spot belongs in this ROI:
                       - yes: Unbleached = whole nucleus
                       - no:  Unbleached = nucleus minus the bleached ROI
     3. Background - a region outside the cell
   If the ROI Manager already holds exactly 3 ROIs (e.g. loaded from a saved
   _ROIs.zip), you can reuse them; they are taken in ROI Manager order and
   the 2nd one is adjusted the same way (spot added back or cut out).
5. Asks for an output folder.
6. Measures the mean intensity of every ROI in every time frame.
7. Saves <image name>.csv (Time, Bleached, Unbleached, Background) and
   <image name>_ROIs.zip (the ROIs), then clears the ROI Manager and closes
   the image.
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
# Settings
# ---------------------------------------------------------------------------

# Where the "Time" column comes from:
#   "metadata" - the time stamp of each frame stored in the microscope file
#                (read with Bio-Formats). Frame 1 is set to 0 s, the others
#                are seconds after frame 1.
#   "rules"    - the TIME_FACTORS rules below.
# With "metadata", if the file has no usable time stamps, the script asks
# whether to fall back to TIME_FACTORS.
TIME_SOURCE = "metadata"

# Two gaps between frames count as the same interval in the Log summary if
# they differ by less than this fraction (timing jitter).
INTERVAL_TOLERANCE = 0.2

# Fallback timing: time between frames, as (frame_limit, interval_in_seconds) rules.
# A frame n uses the interval of the first rule with n < frame_limit; that
# interval is the gap between frame n-1 and frame n.
# Here: frames 1-36 come every 0.659 s, frame 37 onwards every 5 s.
# The last rule must use float("inf") so every frame gets a time.
# Set to None to write the frame number as "Time" instead.
TIME_FACTORS = [(37, 0.659), (float("inf"), 5)]

# Bio-Formats split-channel windows end with " - C=<index>" (index from 0).
# "1" is the second channel of the file.
CHANNEL_TAG = "1"

# Channel to measure (1-based) when the image was NOT split into channels.
# 2 is the same channel as CHANNEL_TAG "1" above.
MEASURE_CHANNEL = 2

# Text Bio-Formats puts between the file name and the channel index.
SPLIT_MARK = " - C="

# Default answer to "include the bleached spot in the Unbleached ROI?".
# The answer you give in the dialog is remembered for the next run
# (stored in Fiji's IJ_Prefs.txt under PREFS_KEY).
INCLUDE_SPOT_DEFAULT = False
PREFS_KEY = "frap_roi.include_spot"

# The 3 ROIs, in the order they are asked for and written to the CSV
# (the same order EasyFRAP expects: ROI1 bleached, ROI2 reference,
# ROI3 background). Each entry: (column name, hint shown in the dialog).
ROI_SPECS = [
    ("Bleached",   "the region that was bleached"),
    ("Unbleached", "outline the WHOLE NUCLEUS, including the bleached spot"),
    ("Background", "a background region outside the cell"),
]


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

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


def select_channel_image(imp):
    """
    Return (image_to_measure, channel_index) and close unused channels.

    - Split-channel image ("name - C=0", "name - C=1", ...): keeps the window
      "name - C=<CHANNEL_TAG>", closes the other channels of the same file and
      measures channel 1 of that window. Images from other files stay open.
    - Not split: uses the image as it is and measures MEASURE_CHANNEL
      (or channel 1 if the image has only one channel).

    Returns (None, None) if the wanted channel window is not open.
    """
    title = imp.getTitle()

    if SPLIT_MARK not in title:
        channel = MEASURE_CHANNEL if imp.getNChannels() >= MEASURE_CHANNEL else 1
        return imp, channel

    prefix = title.rsplit(SPLIT_MARK, 1)[0]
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
        if other_tag.strip() == CHANNEL_TAG:
            target = other
        else:
            siblings.append(other)

    if target is None:
        return None, None

    for other in siblings:
        close_image(other)
    return target, 1


def frame_interval(n, time_factors):
    """Seconds between frame n-1 and frame n, from the time_factors rules."""
    for limit, sec in time_factors:
        if n < limit:
            return sec
    raise ValueError(
        "No time rule covers frame %d: end TIME_FACTORS with "
        "(float('inf'), seconds)." % n)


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


def times_from_rules(nframes, time_factors):
    """
    Time (s) of every frame from the TIME_FACTORS rules. Frame 1 is at the
    first interval (e.g. 0.659 s). None as time_factors gives frame numbers.
    Raises ValueError if the rules do not cover all frames.
    """
    if not time_factors:
        return [float(n) for n in range(1, nframes + 1)]
    frame_interval(nframes, time_factors)  # fail early if rules are incomplete
    times = []
    t = 0.0
    for n in range(1, nframes + 1):
        t += frame_interval(n, time_factors)
        times.append(t)
    return times


def original_file_path(imp):
    """
    Path of the microscope file the image was opened from, or None.
    Uses the file info Bio-Formats stores with the image; if that is
    missing, asks the user to pick the file.
    """
    fi = imp.getOriginalFileInfo()
    if fi is not None and fi.directory and fi.fileName:
        path = os.path.join(fi.directory, fi.fileName)
        if os.path.isfile(path):
            return path
    od = OpenDialog("Original microscope file of: " + imp.getTitle())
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
        Falls back to channel 0 if that channel has none.
    time_in_slices : bool
        True if time is stored as Z in the open image.

    Returns
    -------
    (times, None) with times in seconds, frame 1 = 0, or
    (None, reason) if the time stamps cannot be used.
    """
    # Bio-Formats ships with Fiji; imported here so the rest of the script
    # still runs without it.
    from loci.formats import ImageReader, MetadataTools
    from ome.units import UNITS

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
            return None, ("no image in the file has %d time points "
                          "(does the open image match the file?)" % nframes)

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
        return None, "the file has no time stamps (DeltaT) for its frames"
    stamps = by_channel.get(meta_channel) or by_channel.get(0) \
        or by_channel.values()[0]

    missing = [i + 1 for i in range(nframes) if i not in stamps]
    if missing:
        return None, ("%d of %d frames have no time stamp (first: frame %d)"
                      % (len(missing), nframes, missing[0]))

    raw = [stamps[i] for i in range(nframes)]
    for k in range(1, nframes):
        if raw[k] < raw[k - 1]:
            return None, ("time stamps go backwards at frame %d" % (k + 1))
    return [t - raw[0] for t in raw], None


def describe_intervals(times):
    """
    Summarise frame intervals, e.g.
    "frames 1-36 every 0.659 s; frames 36-85 every 5.000 s".
    Consecutive gaps within INTERVAL_TOLERANCE of each other form one block.
    """
    if len(times) < 2:
        return "single frame"
    gaps = [b - a for a, b in zip(times, times[1:])]
    blocks = []  # [first gap index, last gap index, sum of gaps]
    for i, g in enumerate(gaps):
        if blocks:
            first, last, total = blocks[-1]
            mean = total / (last - first + 1)
            if abs(g - mean) <= INTERVAL_TOLERANCE * max(mean, 1e-9):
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
    Time (s) of every frame, following TIME_SOURCE.
    Returns (times, source_description), or (None, None) if the user stops.
    """
    if TIME_SOURCE == "metadata":
        reason = "no file selected"
        path = original_file_path(imp)
        if path:
            times, reason = times_from_metadata(
                path, imp.getTitle(), nframes, meta_channel, time_in_slices)
            if times is not None:
                return times, "metadata of " + os.path.basename(path)

        # No usable time stamps: offer the TIME_FACTORS rules instead
        gd = GenericDialog("No time stamps")
        gd.addMessage(
            "Could not take frame times from the image metadata:\n"
            "%s.\n\n"
            "Use the TIME_FACTORS rules from the script instead?\n"
            "  %s" % (reason, TIME_FACTORS))
        gd.setOKLabel("Use TIME_FACTORS")
        gd.showDialog()
        if gd.wasCanceled():
            return None, None

    try:
        times = times_from_rules(nframes, TIME_FACTORS)
    except ValueError as e:
        IJ.error(str(e))
        return None, None
    return times, ("TIME_FACTORS %s" % (TIME_FACTORS,) if TIME_FACTORS
                   else "frame numbers")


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


def ask_include_spot():
    """
    Ask whether the Unbleached ROI should include the bleached spot.
    Returns True/False, or None if the user cancels. The answer is
    remembered for the next run.
    """
    last = Prefs.get(PREFS_KEY, "true" if INCLUDE_SPOT_DEFAULT else "false")
    gd = GenericDialog("Unbleached ROI")
    gd.addMessage(
        "For the Unbleached ROI you will outline the whole nucleus.\n"
        "Should it include the bleached spot?\n"
        "  ticked:    Unbleached = whole nucleus\n"
        "  unticked: Unbleached = nucleus minus the bleached ROI")
    gd.addCheckbox("Include bleached spot in Unbleached ROI", last == "true")
    gd.showDialog()
    if gd.wasCanceled():
        return None
    include = gd.getNextBoolean()
    Prefs.set(PREFS_KEY, "true" if include else "false")
    Prefs.savePreferences()
    return include


def pixel_count(roi):
    """Number of pixels inside a ROI (0 if the ROI is empty)."""
    try:
        return len(roi.getContainedPoints())
    except Exception:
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
        Time (s) of each frame, one per time point (see get_times).
    channel : int
        Channel to measure, 1-based.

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

    # Output files are named after the file, without channel suffix/extension
    safe_title = safe_name(imp.getTitle())

    # Keep only the channel to measure
    imp, channel = select_channel_image(imp)
    if imp is None:
        IJ.error("Channel window '...%sC=%s' is not open." % (SPLIT_MARK, CHANNEL_TAG))
        return
    imp.getWindow().toFront()

    # Time of every frame (from metadata, or TIME_FACTORS as fallback).
    # Channel index in the file, from 0: the split-window tag, or the
    # measured channel of an unsplit image.
    nframes, time_in_slices = get_frame_count(imp)
    split = SPLIT_MARK in imp.getTitle()
    meta_channel = int(CHANNEL_TAG) if split else channel - 1
    times, time_source = get_times(imp, nframes, meta_channel, time_in_slices)
    if times is None:
        IJ.log("FRAP ROI: canceled, nothing saved.")
        return
    IJ.log("%s - time from %s: %s"
           % (imp.getTitle(), time_source, describe_intervals(times)))

    # Auto brightness/contrast: changes the display only, not pixel values
    imp.setC(channel)
    imp.getProcessor().resetMinAndMax()
    IJ.run(imp, "Enhance Contrast", "saturated=0.35")
    imp.updateAndDraw()

    # Should the Unbleached ROI include the bleached spot?
    include_spot = ask_include_spot()
    if include_spot is None:
        IJ.log("FRAP ROI: canceled, nothing saved.")
        return

    # The 3 ROIs: bleached, unbleached, background (asked one by one)
    rm = get_rm()
    rois = get_three_rois(imp, rm, include_spot)
    if rois is None:
        IJ.log("FRAP ROI: canceled, nothing saved.")
        return
    names = [label for label, hint in ROI_SPECS]

    # Where to save the CSV and ROI zip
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

    IJ.log("Saved %s and %s (Unbleached %s the bleached spot)"
           % (data_path, zip_path,
              "includes" if include_spot else "excludes"))
    close_image(imp)


main()
