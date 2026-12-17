"""Tests of dimension handling (time, channels, RGB) that do not depend on a
specific cellpose version: segmentation is done by a fake model labelling
bright pixels, so that the number of objects in each plane is known."""

import numpy as np
import pandas as pd
import pytest
import skimage.measure
import tifffile
from qtpy.QtCore import Qt

from napari_serialcellpose import SerialWidget
from napari_serialcellpose.serial_analysis import run_cellpose, insert_plane


class FakeModel:
    """Stand-in for a cellpose model labelling pixels > 0 of the first channel.
    Images passed to eval are recorded."""

    def __init__(self):
        self.inputs = None

    def eval(self, x, **kwargs):
        self.inputs = x
        masks = [skimage.measure.label((im if im.ndim == 2 else im[0]) > 0) for im in x]
        return masks, None, None


def make_planes(n_t, n_c, size=64):
    """Create an array of shape (n_t, n_c, size, size). Plane (t, c) contains
    t+c+1 squares of intensity (c+1)*50, so that both time point and channel
    can be identified from the number of objects."""

    data = np.zeros((n_t, n_c, size, size), dtype=np.uint8)
    for t in range(n_t):
        for c in range(n_c):
            for k in range(t + c + 1):
                data[t, c, 10*k+2:10*k+8, 2:8] = (c+1) * 50
    return data


def write_image(path, n_t=1, n_c=1, rgb=False):
    """Write an image with the content of make_planes. For rgb, the channels
    are stored as samples."""

    path.parent.mkdir(exist_ok=True)
    data = make_planes(n_t, 3 if rgb else n_c)
    if rgb:
        tifffile.imwrite(path, np.moveaxis(data, 1, -1), imagej=True,
                         photometric='rgb', metadata={'axes': 'TYXS'})
    else:
        tifffile.imwrite(path, data, imagej=True, metadata={'axes': 'TCYX'})
    return path


def run(image_path, model=None, **kwargs):
    """Run run_cellpose with the fake model"""

    options = dict(scene=None, cellpose_model=model or FakeModel(),
                   output_path=None, clear_border=False)
    options.update(kwargs)
    return run_cellpose(image_path=image_path, **options)


def test_run_2d_image(tmp_path):
    """Images without time axis give 2D masks and no time_point column"""

    image_path = write_image(tmp_path / 'data' / 'img.tif', n_c=2)
    output, props = run(image_path, output_path=tmp_path, channel_to_segment=2,
                        properties=['area'])

    assert output[0].shape == (64, 64)
    assert output[0].max() == 2
    assert 'time_point' not in props
    assert tifffile.imread(tmp_path / 'img_mask.tif').shape == (64, 64)


@pytest.mark.parametrize('n_c', [1, 2])
def test_run_time_series_all_planes(tmp_path, n_c):
    """With time_point=None all planes are segmented in the correct order"""

    image_path = write_image(tmp_path / 'data' / 'img.tif', n_t=3, n_c=n_c)
    output, props = run(image_path, output_path=tmp_path, time_point=None,
                        channel_to_segment=n_c, properties=['area'])

    mask = output[0]
    assert mask.shape == (3, 64, 64)
    for t in range(3):
        assert mask[t].max() == t + n_c

    assert list(props.columns) == ['time_point', 'label', 'area']
    assert props.groupby('time_point')['label'].max().tolist() == [n_c, n_c+1, n_c+2]

    saved_mask = tifffile.imread(tmp_path / 'img_mask.tif')
    np.testing.assert_array_equal(saved_mask, mask)
    saved_props = pd.read_csv(tmp_path / 'tables' / 'img_props.csv')
    pd.testing.assert_frame_equal(saved_props, props, check_dtype=False)


def test_run_time_series_single_plane_updates_results(tmp_path):
    """Analysing single time points fills the saved stack plane by plane and
    replaces properties of re-analysed time points"""

    image_path = write_image(tmp_path / 'data' / 'img.tif', n_t=3, n_c=2)
    for t in [1, 2, 1]:
        output, props = run(image_path, output_path=tmp_path, time_point=t,
                            channel_to_segment=1, properties=['area'])
        assert output[0].shape == (64, 64)
        assert output[0].max() == t + 1
        assert set(props['time_point']) == {t}

    saved_mask = tifffile.imread(tmp_path / 'img_mask.tif')
    assert saved_mask.shape == (3, 64, 64)
    assert [saved_mask[t].max() for t in range(3)] == [0, 2, 3]

    saved_props = pd.read_csv(tmp_path / 'tables' / 'img_props.csv')
    assert saved_props['time_point'].tolist() == [1, 1, 2, 2, 2]
    assert not saved_props.duplicated(['time_point', 'label']).any()


def test_run_channel_selection(tmp_path):
    """Segmentation and helper channels are passed in the right order and
    intensities are measured in the selected channels"""

    image_path = write_image(tmp_path / 'data' / 'img.tif', n_t=2, n_c=3)
    model = FakeModel()
    output, props = run(image_path, model=model, time_point=None,
                        channel_to_segment=3, channel_helper=1,
                        channel_measure=[0, 2], channel_measure_names=['c0', 'c2'],
                        properties=['intensity_mean'])

    data = make_planes(2, 3)
    assert len(model.inputs) == 2
    for t in range(2):
        np.testing.assert_array_equal(model.inputs[t], data[t, [2, 0]])
        assert output[0][t].max() == t + 3

    # objects of channel 2 are partly absent from channel 0
    props_t0 = props[props['time_point'] == 0]
    assert props_t0['intensity_mean-c2'].tolist() == [150, 150, 150]
    assert props_t0['intensity_mean-c0'].tolist() == [50, 0, 0]


def test_run_rgb_time_series(tmp_path):
    """RGB time series are converted to gray plane-wise"""

    image_path = write_image(tmp_path / 'data' / 'img.tif', n_t=3, rgb=True)
    model = FakeModel()
    output, _ = run(image_path, model=model, time_point=None)

    assert [im.shape for im in model.inputs] == [(64, 64)] * 3
    for t in range(3):
        # union of objects of all channels
        assert output[0][t].max() == t + 3


def test_run_rgb_no_rgb_time_series(tmp_path):
    """RGB time series treated as channels use the selected samples"""

    image_path = write_image(tmp_path / 'data' / 'img.tif', n_t=2, rgb=True)
    model = FakeModel()
    output, props = run(image_path, model=model, time_point=None, force_no_rgb=True,
                        channel_to_segment=2, channel_helper=3,
                        channel_measure=[1], properties=['intensity_mean'])

    data = make_planes(2, 3)
    for t in range(2):
        np.testing.assert_array_equal(model.inputs[t], data[t, [1, 2]])
        assert output[0][t].max() == t + 2
    assert set(props['intensity_mean-0']) == {100}


def test_insert_plane(tmp_path):
    """insert_plane creates, updates or replaces incompatible stacks"""

    mask_path = tmp_path / 'mask.tif'
    plane = np.ones((8, 8), dtype=np.uint16)

    stack = insert_plane(mask_path, plane, 1, 3)
    assert stack.shape == (3, 8, 8)
    assert [stack[t].max() for t in range(3)] == [0, 1, 0]

    tifffile.imwrite(mask_path, stack, photometric='minisblack')
    stack = insert_plane(mask_path, 2 * plane, 2, 3)
    assert [stack[t].max() for t in range(3)] == [0, 1, 2]

    # stack with a different number of time points is discarded
    stack = insert_plane(mask_path, 2 * plane, 0, 4)
    assert stack.shape == (4, 8, 8)
    assert [stack[t].max() for t in range(4)] == [2, 0, 0, 0]


@pytest.mark.parametrize('n_t, n_c, rgb, no_rgb, expected_shapes', [
    (1, 1, False, False, [(64, 64)]),
    (3, 1, False, False, [(3, 64, 64)]),
    (1, 2, False, False, [(64, 64)] * 2),
    (3, 2, False, False, [(3, 64, 64)] * 2),
    (1, 1, True, False, [(64, 64, 3)]),
    (3, 1, True, False, [(3, 64, 64, 3)]),
    (1, 1, True, True, [(64, 64)] * 3),
    (3, 1, True, True, [(3, 64, 64)] * 3),
])
def test_display_dimensions(make_napari_viewer, tmp_path, n_t, n_c, rgb, no_rgb, expected_shapes):
    """Images are displayed with one layer per channel and time as first axis"""

    viewer = make_napari_viewer()
    widget = SerialWidget(viewer)
    widget.check_no_rgb.setChecked(no_rgb)

    image_path = write_image(tmp_path / 'data' / 'img.tif', n_t=n_t, n_c=n_c, rgb=rgb)
    widget.file_list.update_from_path(image_path.parent)
    widget.file_list.setCurrentRow(0)

    assert [layer.data.shape for layer in viewer.layers] == expected_shapes
    assert widget.num_timepoints == n_t


def make_widget(make_napari_viewer, tmp_path, monkeypatch):
    """Create widget using the fake model"""

    viewer = make_napari_viewer()
    widget = SerialWidget(viewer)
    # avoid the custom model which opens a file dialog
    widget.qcbox_model_choice.setCurrentIndex(1)
    monkeypatch.setattr(widget, 'get_cellpose_model', lambda model_type: (FakeModel(), None))
    widget.check_clear_border.setChecked(False)
    widget.output_folder = tmp_path / 'output'
    widget.output_folder.mkdir()
    return viewer, widget


def test_run_on_current_time_series(make_napari_viewer, tmp_path, monkeypatch):
    """Running on current image fills the displayed time point of the mask
    stack and saved results are reloaded when reopening the file"""

    viewer, widget = make_widget(make_napari_viewer, tmp_path, monkeypatch)

    image_path = write_image(tmp_path / 'data' / 'img.tif', n_t=3, n_c=2)
    widget.file_list.update_from_path(image_path.parent)
    widget.file_list.setCurrentRow(0)
    widget.qcbox_channel_to_segment.setCurrentIndex(1)
    widget.check_props.findItems('area', Qt.MatchExactly)[0].setSelected(True)

    viewer.dims.set_current_step(0, 2)
    widget._on_click_run_on_current()
    mask_layer = viewer.layers['mask']

    viewer.dims.set_current_step(0, 0)
    widget._on_click_run_on_current()

    # same layer updated in place
    assert viewer.layers['mask'] is mask_layer
    assert [mask_layer.data[t].max() for t in range(3)] == [1, 0, 3]
    assert set(widget.props_table.to_dataframe()['time_point']) == {0}

    widget.open_file()
    assert [viewer.layers['mask'].data[t].max() for t in range(3)] == [1, 0, 3]
    assert set(widget.props_table.to_dataframe()['time_point']) == {0, 2}


def test_switch_time_series_to_2d(make_napari_viewer, tmp_path, monkeypatch):
    """Number of time points is updated when switching between files"""

    viewer, widget = make_widget(make_napari_viewer, tmp_path, monkeypatch)

    write_image(tmp_path / 'data' / 'a_series.tif', n_t=3)
    write_image(tmp_path / 'data' / 'b_single.tif', n_t=1)
    widget.file_list.update_from_path(tmp_path / 'data')

    widget.file_list.setCurrentRow(0)
    assert widget.num_timepoints == 3

    widget.file_list.setCurrentRow(1)
    assert widget.num_timepoints == 1
    widget._on_click_run_on_current()
    assert viewer.layers['mask'].data.shape == (64, 64)
    assert tifffile.imread(widget.output_folder / 'b_single_mask.tif').shape == (64, 64)


def test_run_on_folder_mixed_dimensions(make_napari_viewer, tmp_path, monkeypatch):
    """Folder with time series and 2D images, processed in a single batch"""

    viewer, widget = make_widget(make_napari_viewer, tmp_path, monkeypatch)

    write_image(tmp_path / 'data' / 'a_series.tif', n_t=3, n_c=2)
    write_image(tmp_path / 'data' / 'b_single.tif', n_t=1, n_c=2)
    widget.file_list.update_from_path(tmp_path / 'data')
    widget.file_list.setCurrentRow(0)
    widget.qcbox_channel_to_segment.setCurrentIndex(2)
    widget.check_props.findItems('area', Qt.MatchExactly)[0].setSelected(True)

    widget._on_click_run_on_folder()

    series_mask = tifffile.imread(widget.output_folder / 'a_series_mask.tif')
    assert [series_mask[t].max() for t in range(3)] == [2, 3, 4]
    single_mask = tifffile.imread(widget.output_folder / 'b_single_mask.tif')
    assert single_mask.shape == (64, 64)
    assert single_mask.max() == 2

    series_props = pd.read_csv(widget.output_folder / 'tables' / 'a_series_props.csv')
    assert set(series_props['time_point']) == {0, 1, 2}
    single_props = pd.read_csv(widget.output_folder / 'tables' / 'b_single_props.csv')
    assert 'time_point' not in single_props

    # filtering on a property with identical values (all squares have the same area)
    widget.choose_filtering_prop.setCurrentText('area')
    assert widget.filterprop_min_slider.value <= widget.filterprop_max_slider.value


def test_channel_selection_kept_when_adding_labels(make_napari_viewer, tmp_path, monkeypatch):
    """Adding labels layers (e.g. filtered mask) doesn't reset channel choices"""

    viewer, widget = make_widget(make_napari_viewer, tmp_path, monkeypatch)

    image_path = write_image(tmp_path / 'data' / 'img.tif', n_c=2)
    widget.file_list.update_from_path(image_path.parent)
    widget.file_list.setCurrentRow(0)
    widget.qcbox_channel_to_segment.setCurrentIndex(2)
    widget.qcbox_channel_helper.setCurrentIndex(1)
    widget.qcbox_channel_analysis.setCurrentRow(1)

    viewer.add_labels(np.zeros((64, 64), dtype=np.uint8), name='other_labels')

    assert widget.get_channels_to_use() == (2, 1, [1])


def test_click_table_time_series(make_napari_viewer, tmp_path, monkeypatch):
    """Clicking a row of the table moves to its time point and selects its label"""

    viewer, widget = make_widget(make_napari_viewer, tmp_path, monkeypatch)

    image_path = write_image(tmp_path / 'data' / 'img.tif', n_t=3)
    widget.file_list.update_from_path(image_path.parent)
    widget.file_list.setCurrentRow(0)
    widget.check_props.findItems('area', Qt.MatchExactly)[0].setSelected(True)
    widget._on_click_run_on_folder()
    widget.open_file()

    df = widget.props_table.to_dataframe()
    row = len(df) - 1
    widget.props_table.native.setCurrentCell(row, 0)
    widget.clicked_table(None)

    assert viewer.dims.current_step[0] == df['time_point'].iloc[row]
    assert viewer.layers['mask'].selected_label == df['label'].iloc[row]
