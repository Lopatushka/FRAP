"""
FRAP ROI measurement script for Fiji (Jython).

Run from the Fiji Script Editor (language: Python) with a FRAP time series
open. Bio-Formats "split channels" imports are supported: the script keeps the
channel window named "... - C=1" and closes the other channels of that file.

Workflow
--------
1. Picks the channel to measure (see CHANNEL_TAG / MEASURE_CHANNEL below).
2. Auto-adjusts brightness/contrast (display only, pixel values unchanged).
3. Asks you to draw 3 ROIs, one at a time, in this order:
     1. Bleached   - the region hit by the bleach laser
     2. Unbleached - you draw the WHOLE NUCLEUS. A dialog first asks whether
                     the bleached spot belongs in this ROI:
                       - yes: Unbleached = whole nucleus
                       - no:  Unbleached = nucleus minus the bleached ROI
     3. Background - a region outside the cell
   If the ROI Manager already holds exactly 3 ROIs (e.g. loaded from a saved
   _ROIs.zip), you can reuse them; they are taken in ROI Manager order and
   the 2nd one is adjusted the same way (spot added back or cut out).
4. Asks for an output folder.
5. Measures the mean intensity of every ROI in every time frame.
6. Saves <image name>.csv (Time, Bleached, Unbleached, Background) and
   <image name>_ROIs.zip (the ROIs), then clears the ROI Manager and closes
   the image.
"""

from ij import IJ, WindowManager, Prefs
from ij.plugin.frame import RoiManager
from ij.measure import ResultsTable
from ij.measure import Measurements
from ij.gui import GenericDialog, NonBlockingGenericDialog, ShapeRoi
import os

# ---------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------

# Time between frames, as (frame_limit, interval_in_seconds) rules.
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
    bleached spot included or cut out (include_spot, see make_unbleached). The final ROIs are put in the ROI Manager, named after ROI_SPECS,
    so the saved _ROIs.zip has the same names and order as the CSV.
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

def measure_rois(imp, rois, names, time_factors=None, channel=1):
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
    time_factors : list of (frame_limit, seconds) or None
        Frame-interval rules, see TIME_FACTORS. Frame 1 is written at the
        first interval (e.g. 0.659 s), not at 0. None writes frame numbers.
    channel : int
        Channel to measure, 1-based.

    Returns
    -------
    ResultsTable with a "Time" column and one column per ROI, in the
    order of rois.
    """
    nframes = imp.getNFrames()
    time_in_slices = False
    if nframes == 1 and imp.getNSlices() > 1:
        # Time series stored as Z slices (no frame dimension set)
        nframes = imp.getNSlices()
        time_in_slices = True

    # Fail before measuring if the time rules do not cover the last frame
    if time_factors:
        frame_interval(nframes, time_factors)

    rt = ResultsTable()
    time = 0.0

    for n in range(1, nframes + 1):
        # setPosition(channel, slice, frame)
        if time_in_slices:
            imp.setPosition(channel, n, 1)
        else:
            imp.setPosition(channel, 1, n)

        rt.incrementCounter()
        if time_factors:
            time += frame_interval(n, time_factors)
            rt.addValue("Time", time)
        else:
            rt.addValue("Time", n)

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
    try:
        data = measure_rois(imp, rois, names,
                            time_factors=TIME_FACTORS, channel=channel)
    except ValueError as e:
        IJ.error(str(e))
        return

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
