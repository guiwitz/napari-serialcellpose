import pooch
from napari_serialcellpose import SerialWidget
import numpy as np
import pandas as pd

from pathlib import Path
import shutil
from qtpy.QtCore import Qt
from importlib.metadata import version
import pytest

# tests using the cyto2 model need cellpose 3, only installable on python < 3.13
requires_cellpose3 = pytest.mark.skipif(
    int(version('cellpose').split('.')[0]) != 3,
    reason='requires cellpose 3'
)

def test_load_single_image(make_napari_viewer):
    
    viewer = make_napari_viewer()
    widget = SerialWidget(viewer)

    mypath = Path('src/napari_serialcellpose/_tests/data/single_file_singlechannel/')
              
    widget.file_list.update_from_path(mypath)
    assert len(viewer.layers) == 0 
    widget.file_list.setCurrentRow(0)
    assert len(viewer.layers) == 1

@requires_cellpose3
def test_analyse_single_image_no_save(make_napari_viewer):
    
    viewer = make_napari_viewer()
    widget = SerialWidget(viewer)

    mypath = Path('src/napari_serialcellpose/_tests/data/single_file_singlechannel/')
              
    widget.file_list.update_from_path(mypath)
    widget.file_list.setCurrentRow(0)

    # Check that selecting cyto2 displays diameter choice
    assert widget.spinbox_diameter.isVisible() is False
    widget.qcbox_model_choice.setCurrentIndex(
        [widget.qcbox_model_choice.itemText(i) for i in range(widget.qcbox_model_choice.count())].index('cyto2')
    )
    # not working for some reason
    #assert widget.spinbox_diameter.isVisible() is True
    
    # set diameter and run segmentation
    widget.spinbox_diameter.setValue(70)
    widget._on_click_run_on_current()

    # check that segmentatio has been added, named 'mask' and results in 33 objects
    assert len(viewer.layers) == 2
    assert viewer.layers[1].name == 'mask'
    assert viewer.layers[1].data.max() == 33

@requires_cellpose3
def test_analyse_single_image_save(make_napari_viewer):
    
    viewer = make_napari_viewer()
    widget = SerialWidget(viewer)

    mypath = Path('src/napari_serialcellpose/_tests/data/single_file_multichannel')
              
    output_dir = Path('src/napari_serialcellpose/_tests/data/analyzed_single')
    if output_dir.exists():
        shutil.rmtree(output_dir)
    output_dir.mkdir(exist_ok=True)

    widget.file_list.update_from_path(mypath)
    widget.output_folder = output_dir
    widget.file_list.setCurrentRow(0)
    # Check that selecting cyto2 displays diameter choice
    assert widget.spinbox_diameter.isVisible() is False
    widget.qcbox_model_choice.setCurrentIndex(
        [widget.qcbox_model_choice.itemText(i) for i in range(widget.qcbox_model_choice.count())].index('cyto2')
    )
    # not working for some reason
    #assert widget.spinbox_diameter.isVisible() is True
    
    # set diameter and run segmentation
    widget.spinbox_diameter.setValue(60)
    widget.qcbox_channel_to_segment.setCurrentIndex(2)
    widget.qcbox_channel_helper.setCurrentIndex(1)
    widget.check_clear_border.setChecked(False)

    # set area and intensity_mean as selected from qlistwidget
    widget.check_props.findItems('area', Qt.MatchExactly)[0].setSelected(True)
    widget.check_props.findItems('intensity_mean', Qt.MatchExactly)[0].setSelected(True)
    widget.qcbox_channel_analysis.setCurrentRow(1)

    widget._on_click_run_on_current()

    assert len(list(output_dir.glob('*mask.tif'))) == 1
    assert len(list(output_dir.joinpath('tables').glob('*_props.csv'))) == 1

@requires_cellpose3
def test_analyse_single_multiscene_image(make_napari_viewer):
    
    viewer = make_napari_viewer()
    widget = SerialWidget(viewer)

    import pooch
    mypath = Path('src/napari_serialcellpose/_tests/data/single_file_multiscene/')
    mypath.mkdir(exist_ok=True)
    pooch.retrieve(
            url="https://downloads.openmicroscopy.org/images/ND2/zenodo-15046688/N1_file_bugged_raw-version.nd2",
            known_hash=None,
            fname = 'N1_file_bugged_raw-version.nd2',
            path=mypath
            )

    output_dir = Path('src/napari_serialcellpose/_tests/data/analyzed_single_multiscene')
    if output_dir.exists():
        shutil.rmtree(output_dir)
    output_dir.mkdir(exist_ok=True)

    widget.file_list.update_from_path(mypath)
    widget.output_folder = output_dir
    widget.file_list.setCurrentRow(0)

    widget.qcbox_model_choice.setCurrentIndex(
        [widget.qcbox_model_choice.itemText(i) for i in range(widget.qcbox_model_choice.count())].index('cyto2')
    )
    
    # set diameter and run segmentation
    widget.spinbox_diameter.setValue(200)
    widget._on_click_run_on_current()

    assert len(list(output_dir.glob('*scene0_mask.tif'))) == 1

@requires_cellpose3
def test_analyse_multi_image(make_napari_viewer):
    """Test analysis of multiple images in a folder. No properties are analyzed."""
    viewer = make_napari_viewer()
    widget = SerialWidget(viewer)


    mypath = Path('src/napari_serialcellpose/_tests/data/multifile/')
    output_dir = Path('src/napari_serialcellpose/_tests/data/analyzed_multiple')
    if output_dir.exists():
        shutil.rmtree(output_dir)
    output_dir.mkdir(exist_ok=True)

    widget.file_list.update_from_path(mypath)
    widget.output_folder = output_dir
    widget.file_list.setCurrentRow(0)

    widget.qcbox_model_choice.setCurrentIndex(
        [widget.qcbox_model_choice.itemText(i) for i in range(widget.qcbox_model_choice.count())].index('cyto2'))
    widget.spinbox_diameter.setValue(70)
    widget._on_click_run_on_current()

    assert len(list(output_dir.glob('*mask.tif'))) == 1

    widget._on_click_run_on_folder()
    assert len(list(output_dir.glob('*mask.tif'))) == 4

@requires_cellpose3
def test_analyse_multi_image_props(make_napari_viewer):

    viewer = make_napari_viewer()
    widget = SerialWidget(viewer)

    mypath = Path('src/napari_serialcellpose/_tests/data/multifile/')
    output_dir = Path('src/napari_serialcellpose/_tests/data/analyzed_multiple3')
    if output_dir.exists():
        shutil.rmtree(output_dir)
    output_dir.mkdir(exist_ok=True)

    widget.file_list.update_from_path(mypath)
    widget.output_folder = output_dir
    widget.file_list.setCurrentRow(0)

    widget.qcbox_model_choice.setCurrentIndex(
        [widget.qcbox_model_choice.itemText(i) for i in range(widget.qcbox_model_choice.count())].index('cyto2'))
    widget.spinbox_diameter.setValue(70)
    widget.qcbox_channel_to_segment.setCurrentIndex(2)
    widget.qcbox_channel_helper.setCurrentIndex(1)
    widget.check_props.findItems('area', Qt.MatchExactly)[0].setSelected(True)
    widget.check_props.findItems('intensity_mean', Qt.MatchExactly)[0].setSelected(True)
    widget.qcbox_channel_analysis.setCurrentRow(1)

    widget._on_click_run_on_folder()
    assert len(list(output_dir.glob('*mask.tif'))) == 4

    # check that the properties are correct
    df = pd.read_csv(output_dir.joinpath(
        'tables',
        Path(widget.file_list.currentItem().text()).stem + '_props.csv'
    )
    )
    # check number of columns in df
    assert df.shape[1] == 2

@requires_cellpose3
def test_analyse_multichannels(make_napari_viewer):
    """Test that multiple channels can be used for intensity measurements"""
    viewer = make_napari_viewer()
    widget = SerialWidget(viewer)

    mypath = Path('src/napari_serialcellpose/_tests/data/single_file_multichannel/')
    output_dir = Path('src/napari_serialcellpose/_tests/data/analyzed_single_multichannelprops')
    if output_dir.exists():
        shutil.rmtree(output_dir)
    output_dir.mkdir(exist_ok=True)

    widget.file_list.update_from_path(mypath)
    widget.output_folder = output_dir
    widget.file_list.setCurrentRow(0)

    widget.qcbox_model_choice.setCurrentIndex(
        [widget.qcbox_model_choice.itemText(i) for i in range(widget.qcbox_model_choice.count())].index('cyto2'))
    widget.spinbox_diameter.setValue(70)
    widget.qcbox_channel_to_segment.setCurrentIndex(2)
    widget.qcbox_channel_helper.setCurrentIndex(1)
    widget.check_props.findItems('area', Qt.MatchExactly)[0].setSelected(True)
    widget.check_props.findItems('intensity_mean', Qt.MatchExactly)[0].setSelected(True)
    widget.qcbox_channel_analysis.item(0).setSelected(True)
    widget.qcbox_channel_analysis.item(1).setSelected(True)

    widget._on_click_run_on_folder()

    # check that the properties are correct
    df = pd.read_csv(output_dir.joinpath(
        'tables',
        Path(widget.file_list.currentItem().text()).stem + '_props.csv'
    )
    )
    # check number of columns in df
    assert df.shape[1] == 3

@requires_cellpose3
def test_mask_loading(make_napari_viewer):

    viewer = make_napari_viewer()
    widget = SerialWidget(viewer)

    mypath = Path('src/napari_serialcellpose/_tests/data/multifile/')
    output_dir = Path('src/napari_serialcellpose/_tests/data/analyzed_multiple2')
    if output_dir.exists():
        shutil.rmtree(output_dir)
    output_dir.mkdir(exist_ok=True)

    widget.file_list.update_from_path(mypath)
    widget.output_folder = output_dir
    widget.file_list.setCurrentRow(0)

    widget.qcbox_model_choice.setCurrentIndex(
        [widget.qcbox_model_choice.itemText(i) for i in range(widget.qcbox_model_choice.count())].index('cyto2'))
    widget.spinbox_diameter.setValue(70)
    widget._on_click_run_on_current()

    # check that when selecting the second file, we get only 2 channels and no mask
    widget.file_list.setCurrentRow(1)
    assert len(viewer.layers) == 2

    # check that when selecting the first file, we get  2 channels and a mask
    widget.file_list.setCurrentRow(0)
    assert len(viewer.layers) == 3

@requires_cellpose3
def test_analyse_single_image_options_yml(make_napari_viewer):
    
    viewer = make_napari_viewer()
    widget = SerialWidget(viewer)

    mypath = Path('src/napari_serialcellpose/_tests/data/single_file_multichannel')
    yml_path = Path('src/napari_serialcellpose/_tests/my_options.yml')
              
    widget.file_list.update_from_path(mypath)
    widget.file_list.setCurrentRow(0)
    
    # set diameter and run segmentation
    widget.spinbox_diameter.setValue(70)

    widget.qcbox_model_choice.setCurrentIndex(
        [widget.qcbox_model_choice.itemText(i) for i in range(widget.qcbox_model_choice.count())].index('cyto2'))
    widget.qcbox_channel_to_segment.setCurrentIndex(2)
    widget.qcbox_channel_helper.setCurrentIndex(1)

    # overwrite options from yml file
    widget.options_file_path = yml_path

    widget._on_click_run_on_current()

    # check that because of small diameter from yml file, we get only 5 elements
    assert viewer.layers[2].data.max() < 10

def make_time_series():
    """Create a time series with 3 time points from a two-channel image"""

    import tifffile
    from bioio import BioImage

    mypath = Path('src/napari_serialcellpose/_tests/data/single_file_timelapse/')
    mypath.mkdir(exist_ok=True)
    tile = BioImage('src/napari_serialcellpose/_tests/data/multifile/tile_0_0.tif').data[0,:,0]
    time_series = np.stack([tile, tile[:,::-1], tile[:,:,::-1]], axis=0)
    tifffile.imwrite(mypath.joinpath('timelapse.tif'), time_series, imagej=True, metadata={'axes': 'TCYX'})

    return mypath

def test_load_time_series(make_napari_viewer):
    """Test that time series are displayed as stacks"""

    viewer = make_napari_viewer()
    widget = SerialWidget(viewer)

    mypath = make_time_series()

    widget.file_list.update_from_path(mypath)
    widget.file_list.setCurrentRow(0)

    # check that whole stack is displayed
    assert len(viewer.layers) == 2
    assert viewer.layers[0].data.shape == (3, 256, 256)

@requires_cellpose3
def test_analyse_time_series(make_napari_viewer):
    """Test that single image analysis only processes the current time point
    and that folder analysis processes the whole stack with plane-wise properties."""

    import tifffile

    viewer = make_napari_viewer()
    widget = SerialWidget(viewer)

    mypath = make_time_series()

    output_dir = Path('src/napari_serialcellpose/_tests/data/analyzed_timelapse')
    if output_dir.exists():
        shutil.rmtree(output_dir)
    output_dir.mkdir(exist_ok=True)

    widget.file_list.update_from_path(mypath)
    widget.output_folder = output_dir
    widget.file_list.setCurrentRow(0)

    widget.qcbox_model_choice.setCurrentIndex(
        [widget.qcbox_model_choice.itemText(i) for i in range(widget.qcbox_model_choice.count())].index('cyto2'))
    widget.spinbox_diameter.setValue(70)
    widget.qcbox_channel_to_segment.setCurrentIndex(2)
    widget.qcbox_channel_helper.setCurrentIndex(1)
    widget.check_props.findItems('area', Qt.MatchExactly)[0].setSelected(True)
    widget.check_props.findItems('intensity_mean', Qt.MatchExactly)[0].setSelected(True)
    widget.qcbox_channel_analysis.setCurrentRow(1)

    # single image analysis only processes the current time point
    viewer.dims.set_current_step(0, 1)
    widget._on_click_run_on_current()

    mask = viewer.layers['mask'].data
    assert mask.shape == (3, 256, 256)
    assert mask[1].max() > 0
    assert mask[0].max() == 0 and mask[2].max() == 0
    df = widget.props_table.to_dataframe()
    assert 'time_point' in df.columns
    assert set(df['time_point']) == {1}
    saved_mask = tifffile.imread(output_dir.joinpath('timelapse_mask.tif'))
    assert saved_mask.shape == (3, 256, 256)
    assert saved_mask[0].max() == 0

    # filtering works plane-wise
    widget.choose_filtering_prop.addItems(['area'])
    widget.choose_filtering_prop.setCurrentText('area')
    assert viewer.layers['filtered_mask'].data.shape == (3, 256, 256)

    # folder analysis processes whole stack
    widget._on_click_run_on_folder()

    saved_mask = tifffile.imread(output_dir.joinpath('timelapse_mask.tif'))
    assert saved_mask.shape == (3, 256, 256)
    assert all(saved_mask[t].max() > 0 for t in range(3))

    df = pd.read_csv(output_dir.joinpath('tables', 'timelapse_props.csv'))
    assert df.shape[1] == 4
    assert list(df.columns[:3]) == ['time_point', 'label', 'area']
    # intensity is measured in the selected channel
    assert (df[df.columns[3]] > 0).all()
    assert set(df['time_point']) == {0, 1, 2}
    for t in range(3):
        assert df[df['time_point'] == t]['label'].max() == saved_mask[t].max()

    # reopening the file loads the mask stack and its properties
    widget.open_file()
    assert viewer.layers['mask'].data.shape == (3, 256, 256)
    assert set(widget.props_table.to_dataframe()['time_point']) == {0, 1, 2}