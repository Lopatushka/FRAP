"""
FRAP ROI measurement script for Fiji (Jython).

Run from the Fiji Script Editor (language: Python) with a FRAP time series
open. Bio-Formats "split channels" imports are supported: the script keeps the
channel window named "... - C=1" and closes the other channels of that file.

Workflow
--------
1. Picks the channel to measure (see CHANNEL_TAG / MEASURE_CHANNEL below).
2. Auto-adjusts brightness/contrast (display only, pixel values unchanged).
3. Asks you to draw ROIs and add them to the ROI Manager (if it is empty).
4. Asks for an output folder.
5. Measures the mean intensity of every ROI in every time frame.
6. Saves <image name>.csv (Time + one column per ROI) and
   <image name>_ROIs.zip (the ROIs), then clears the ROI Manager and closes
   the image.
"""

from ij import IJ, WindowManager
from ij.plugin.frame import RoiManager
from ij.measure import ResultsTable
from ij.measure import Measurements
from ij.gui import NonBlockingGenericDialog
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


def unique_roi_names(rois):
    """
    Column name for each ROI: its ROI Manager name, or ROI_01, ROI_02, ...
    if it has none. Repeated names get _2, _3, ... so no column is
    overwritten.
    """
    names = []
    seen = {}
    for i, roi in enumerate(rois):
        name = roi.getName()
        if name is None or name.strip() == "":
            name = "ROI_%02d" % (i + 1)
        if name in seen:
            seen[name] += 1
            name = "%s_%d" % (name, seen[name])
        else:
            seen[name] = 1
        names.append(name)
    return names


# ---------------------------------------------------------------------------
# Measurement
# ---------------------------------------------------------------------------

def measure_rois(imp, rois, time_factors=None, channel=1):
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
    time_factors : list of (frame_limit, seconds) or None
        Frame-interval rules, see TIME_FACTORS. Frame 1 is written at the
        first interval (e.g. 0.659 s), not at 0. None writes frame numbers.
    channel : int
        Channel to measure, 1-based.

    Returns
    -------
    ResultsTable with a "Time" column and one column per ROI.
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

    names = unique_roi_names(rois)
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

    # ROIs: use those already in the ROI Manager, or wait for the user
    rm = get_rm()
    rois = rm.getRoisAsArray()
    if rois is None or len(rois) == 0:
        gd = NonBlockingGenericDialog("ROI Manager is empty")
        gd.addMessage(
            "Draw ROI(s) on the image, then click 'Add' in ROI Manager.\n"
            "When finished, click OK here to continue."
        )
        gd.showDialog()  # non-blocking: the image and ROI Manager stay usable
        if gd.wasCanceled():
            IJ.error("Canceled. Stopping.")
            return
        rois = rm.getRoisAsArray()  # re-read after the user added ROIs

    if rois is None or len(rois) == 0:
        IJ.error("Still no ROIs in ROI Manager. Stopping.")
        return

    # Where to save the CSV and ROI zip
    output_dir = IJ.getDirectory("Choose a directory to save data")
    if output_dir is None:
        IJ.error("No output directory selected!")
        return

    # Mean intensity over time for every ROI
    try:
        data = measure_rois(imp, rois, time_factors=TIME_FACTORS, channel=channel)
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

    IJ.log("Saved %s and %s" % (data_path, zip_path))
    close_image(imp)


main()
