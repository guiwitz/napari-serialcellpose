from qtpy.QtWidgets import (QWidget, QVBoxLayout,QFileDialog, QPushButton,
QSpinBox, QDoubleSpinBox, QLabel, QGridLayout, QHBoxLayout, QGroupBox, QComboBox, QTabWidget,
QCheckBox, QListWidget, QAbstractItemView)
from qtpy.QtCore import Qt
import magicgui.widgets
from magicgui.widgets import Table
from napari.layers import Image
from yaml import ScalarNode

from .folder_list_widget import FolderList
from .serial_analysis import run_cellpose, load_props, load_allprops

from pathlib import Path
import skimage.io
import tifffile
from skimage.measure._regionprops import PROPS
import numpy as np
from cellpose import models
from bioio import BioImage
from natsort import natsorted

import matplotlib
matplotlib.use('Qt5Agg')
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg, NavigationToolbar2QT as NavigationToolbar
from matplotlib.figure import Figure

from .utils import get_cp_version
from .serial_analysis import get_scenes
__cp_version__ = get_cp_version()

class SerialWidget(QWidget):
    """
    Implementation of a napari widget allowing to select a folder filled with images and 
    segment them using cellpose.
    """
    def __init__(self, napari_viewer):
        super().__init__()
        self.viewer = napari_viewer

        self.cellpose_model_path = None
        self.cellpose_model = None
        self.output_folder = None
        self.props_table = None
        self.allprops = None
        self.options_file_path = None
        self.num_timepoints = 1

        self.main_layout = QVBoxLayout()
        self.setLayout(self.main_layout)

        self.tabs = QTabWidget()
        self.main_layout.addWidget(self.tabs)

        # segmentation tab
        self.segmentation = QWidget()
        self._segmentation_layout = QVBoxLayout()
        self.segmentation.setLayout(self._segmentation_layout)
        self.tabs.addTab(self.segmentation, 'Segmentation')

        # channels tab
        self.options_tab = QWidget()
        self._options_tab_layout = QVBoxLayout()
        self.options_tab.setLayout(self._options_tab_layout)
        self.tabs.addTab(self.options_tab, 'Options')

        # properties tab
        self.properties = QWidget()
        self._properties_layout = QVBoxLayout()
        self.properties.setLayout(self._properties_layout)
        self.tabs.addTab(self.properties, 'Properties')

        # summary tab
        self.summary = QWidget()
        self._summary_layout = QGridLayout()# QVBoxLayout()
        self.summary.setLayout(self._summary_layout)
        self.tabs.addTab(self.summary, 'Summary')

        self._segmentation_layout.addWidget(QLabel("List of images"))

        self.file_list = FolderList(napari_viewer)
        self._segmentation_layout.addWidget(self.file_list)
        self.spinbox_multi_image = QSpinBox()
        self.spinbox_multi_image.setValue(0)
        self.spinbox_multi_image.setMaximum(0)
        self.spinbox_multi_image.hide()
        self.spinbox_multi_image.setEnabled(False)
        self._segmentation_layout.addWidget(self.spinbox_multi_image)

        self.folder_group = VHGroup('Folder selection')
        self._segmentation_layout.addWidget(self.folder_group.gbox)

        self.btn_select_file_folder = QPushButton("Select data folder")
        self.folder_group.glayout.addWidget(self.btn_select_file_folder)

        self.btn_select_output_folder = QPushButton("Select output folder")
        self.folder_group.glayout.addWidget(self.btn_select_output_folder)

        self.qcbox_model_choice = QComboBox(visible=True)
        if __cp_version__ > 3:
            self.qcbox_model_choice.addItems([
                'custom', 'cpsam', 'cpsam_v2', 'cpdino', 'cpdino_vitb'])
        else:
            self.qcbox_model_choice.addItems([
                'custom', 'cyto', 'cyto2', 'nuclei', 'tissuenet'])
        self.folder_group.glayout.addWidget(self.qcbox_model_choice)

        self.btn_select_cellpose_model = QPushButton("Select custom cellpose model file")
        self.folder_group.glayout.addWidget(self.btn_select_cellpose_model)

        self.run_group = VHGroup('Run analysis')
        self._segmentation_layout.addWidget(self.run_group.gbox)

        self.btn_run_on_current = QPushButton("Run on current image")
        self.run_group.glayout.addWidget(self.btn_run_on_current)

        self.btn_run_on_folder = QPushButton("Run on folder")
        self.run_group.glayout.addWidget(self.btn_run_on_folder)

        self.check_usegpu = QCheckBox('Use GPU')
        self.run_group.glayout.addWidget(self.check_usegpu)

        self._options_tab_layout.setAlignment(Qt.AlignTop)
        self.options_group = VHGroup('Segmentation Options', orientation='G')
        self._options_tab_layout.addWidget(self.options_group.gbox)

        self.options_group.glayout.addWidget(QLabel("Batch size"), 0, 0, 1, 1)
        self.spinbox_batch_size = QSpinBox()
        self.spinbox_batch_size.setValue(3)
        self.options_group.glayout.addWidget(self.spinbox_batch_size, 0, 1, 1, 1)

        # Not yet implemented
        # self.options_group.glayout.addWidget(QLabel("Rescaling factor"), 1, 0, 1, 1)
        # self.spinbox_rescaling = QSpinBox()
        # self.spinbox_rescaling.setValue(1)
        # self.options_group.glayout.addWidget(self.spinbox_rescaling, 1, 1, 1, 1)

        self.flow_threshold_label = QLabel("Flow threshold")
        self.options_group.glayout.addWidget(self.flow_threshold_label, 3, 0, 1, 1)
        self.flow_threshold = QDoubleSpinBox()
        self.flow_threshold.setSingleStep(0.1)
        self.flow_threshold.setMaximum(10)
        self.flow_threshold.setMinimum(-10)
        self.flow_threshold.setValue(0.4)
        self.options_group.glayout.addWidget(self.flow_threshold, 3, 1, 1, 1)

        self.cellprob_threshold_label = QLabel("Cell probability threshold")
        self.options_group.glayout.addWidget(self.cellprob_threshold_label, 4, 0, 1, 1)
        self.cellprob_threshold = QDoubleSpinBox()
        self.cellprob_threshold.setSingleStep(0.1)
        self.cellprob_threshold.setMaximum(10)
        self.cellprob_threshold.setMinimum(-10)
        self.cellprob_threshold.setValue(0.0)
        self.options_group.glayout.addWidget(self.cellprob_threshold, 4, 1, 1, 1)

        self.check_clear_border = QCheckBox('Clear labels on border')
        self.check_clear_border.setChecked(True)
        self.options_group.glayout.addWidget(self.check_clear_border)

        self.btn_select_options_file = QPushButton("Select options yaml file")
        self.btn_select_options_file.setToolTip(("Select a yaml file containing special options for "
            "the cellpose model eval segmentation function"))
        self.options_group.glayout.addWidget(self.btn_select_options_file, 5, 0, 1, 1)

        self.check_no_rgb = QCheckBox("Do not treat as RGB")
        self.check_no_rgb.setToolTip(("In case aicsimageio interprets your channels as being RGB, "
            "force it to use the three images as channels"))
        self.options_group.glayout.addWidget(self.check_no_rgb, 6, 0, 1, 1)


        self.property_options_group = VHGroup('Properties Options', orientation='G')
        self._options_tab_layout.addWidget(self.property_options_group.gbox)

        props_types = [
            'size', 'intensity', 'perimeter', 'shape', 'position',
            'moments']
        props_types = natsorted(set(PROPS.values()))
        self.check_props = QListWidget()#{}
        self.check_props.setSelectionMode(QAbstractItemView.ExtendedSelection)
        for p in props_types:
            self.check_props.addItem(p)
        self.property_options_group.glayout.addWidget(self.check_props, 0, 1, 1, 1)
        
        self.property_options_group.glayout.addWidget(QLabel('Analysis channel'), 1, 0, 1, 1)
        self.qcbox_channel_analysis = QListWidget()
        self.qcbox_channel_analysis.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.property_options_group.glayout.addWidget(self.qcbox_channel_analysis, 1,1,1,1)
        
        self.mainoptions_group = VHGroup('Main options', orientation='G')
        self._segmentation_layout.addWidget(self.mainoptions_group.gbox)

        self.mainoptions_group.glayout.addWidget(QLabel('Channel to segment'), 0, 0, 1, 1)
        self.qcbox_channel_to_segment = QComboBox()
        self.mainoptions_group.glayout.addWidget(self.qcbox_channel_to_segment, 0,1,1,1)
        self.mainoptions_group.glayout.addWidget(QLabel('Helper channel'), 1, 0, 1, 1)
        self.qcbox_channel_helper = QComboBox()
        self.mainoptions_group.glayout.addWidget(self.qcbox_channel_helper, 1,1,1,1)
        self.diameter_label = QLabel("Diameter", visible=False)
        self.mainoptions_group.glayout.addWidget(self.diameter_label, 3, 0, 1, 1)
        self.spinbox_diameter = QSpinBox(visible=False)
        self.spinbox_diameter.setValue(30)
        self.spinbox_diameter.setMaximum(1000)
        self.mainoptions_group.glayout.addWidget(self.spinbox_diameter, 3, 1, 1, 1)

        self.plot_group = VHGroup('Plots')
        self._properties_layout.addWidget(self.plot_group.gbox)

        self.props_to_plot1 = QComboBox()
        self.props_to_plot2 = QComboBox()
        self.plot_group.glayout.addWidget(self.props_to_plot1)
        self.plot_group.glayout.addWidget(self.props_to_plot2)

        self.sc = MplCanvas(self, row=1, col=2, width=6, height=4, dpi=100)
        self.toolbar = NavigationToolbar(self.sc, self)
        self.plot_group.glayout.addWidget(self.toolbar)
        self.plot_group.glayout.addWidget(self.sc)

        self.sc_sum = MplCanvas(self, row=1, col=2, width=6, height=4, dpi=100)
        self.toolbar_sum = NavigationToolbar(self.sc_sum, self)
        self._summary_layout.addWidget(self.toolbar_sum, 0, 0, 1, 2)
        self._summary_layout.addWidget(self.sc_sum, 1, 0, 1, 2)
        self.btn_load_summary = QPushButton("Load summary")
        self._summary_layout.addWidget(self.btn_load_summary, 2, 0, 1, 2)

        self.summary_props_to_plot1 = QComboBox()
        self.summary_props_to_plot2 = QComboBox()
        self._summary_layout.addWidget(QLabel('Property 1'), 3, 0, 1, 1)
        self._summary_layout.addWidget(self.summary_props_to_plot1, 3, 1, 1, 1)
        self._summary_layout.addWidget(QLabel('Property 1'), 4, 0, 1, 1)
        self._summary_layout.addWidget(self.summary_props_to_plot2, 4, 1, 1, 1)

        self._summary_layout.addWidget(QLabel('Filtering property'), 5, 0, 1, 1)
        self.choose_filtering_prop = QComboBox()
        self._summary_layout.addWidget(self.choose_filtering_prop, 5, 1, 1, 1)

        self._summary_layout.addWidget(QLabel('Filtering min'), 6, 0, 1, 1)
        self.filterprop_min_slider = magicgui.widgets.FloatSlider(min=0, max=1, step=0.01, value=1)
        self._summary_layout.addWidget(self.filterprop_min_slider.native, 6, 1, 1, 1)
        self._summary_layout.addWidget(QLabel('Filtering max'), 7, 0, 1, 1)
        self.filterprop_max_slider = magicgui.widgets.FloatSlider(min=0, max=1, step=0.01, value=1)
        self._summary_layout.addWidget(self.filterprop_max_slider.native, 7, 1, 1, 1)

        self.add_connections()

    def add_connections(self):
        """Add callbacks"""

        self.btn_select_file_folder.clicked.connect(self._on_click_select_file_folder)
        self.btn_select_cellpose_model.clicked.connect(self._on_click_select_cellpose_model)
        self.btn_select_options_file.clicked.connect(self._on_click_select_options_file)
        self.btn_select_output_folder.clicked.connect(self._on_click_select_output_folder)
        self.file_list.currentItemChanged.connect(self._on_select_file)
        self.spinbox_multi_image.valueChanged.connect(self._on_change_scene)
        self.btn_run_on_current.clicked.connect(self._on_click_run_on_current)
        self.btn_run_on_folder.clicked.connect(self._on_click_run_on_folder)
        self.qcbox_model_choice.currentTextChanged.connect(self._on_change_modeltype)
        self.btn_load_summary.clicked.connect(self._on_click_load_summary)
        self.filterprop_min_slider.changed.connect(self.update_filterprop)
        self.filterprop_max_slider.changed.connect(self.update_filterprop)
        self.props_to_plot1.currentIndexChanged.connect(self._on_choose_props_to_plot)
        self.props_to_plot2.currentIndexChanged.connect(self._on_choose_props_to_plot)
        self.summary_props_to_plot1.currentIndexChanged.connect(self.update_filterprop)
        self.summary_props_to_plot2.currentIndexChanged.connect(self.update_filterprop)
        self.choose_filtering_prop.currentIndexChanged.connect(self._on_update_filtering_sliders)
        self.viewer.layers.events.inserted.connect(self._on_change_layers)

    def open_file(self, first_time=True):
        """Open file selected in list. Returns True if file was opened."""
        
        # clear existing layers.
        while len(self.viewer.layers) > 0:
            self.viewer.layers.clear()

        # if file list is empty stop here
        if self.file_list.currentItem() is None:
            return False
        
        # open image
        image_name = self.file_list.currentItem().text()
        image_path = self.file_list.folder_path.joinpath(image_name)

        img = BioImage(image_path)
        img_channel_names = img.channel_names
        num_scenes = len(img.scenes)
        if num_scenes > 1:
            self.spinbox_multi_image.show()
            self.spinbox_multi_image.setEnabled(True)
        else:
            self.spinbox_multi_image.hide()
            self.spinbox_multi_image.setEnabled(False)
        if first_time:
            self.spinbox_multi_image.valueChanged.disconnect(self._on_change_scene)
            self.spinbox_multi_image.setMaximum(num_scenes-1)
            self.spinbox_multi_image.setValue(0)
            self.spinbox_multi_image.valueChanged.connect(self._on_change_scene)
        else:
            scene_index = self.spinbox_multi_image.value()
            img.set_scene(scene_index)

        # for time series, load all time points
        self.num_timepoints = img.dims.T
        time_series = self.num_timepoints > 1
        t_sel = slice(None) if time_series else 0
        t_offset = 1 if time_series else 0
        if img.dims.C == 1:
            if 'S' in img.dims.order:
                if img.dims.S == 1:
                    self.viewer.add_image(img.data[t_sel,0,0], name=img_channel_names[0])
                else:
                    if self.check_no_rgb.isChecked():
                        self.viewer.add_image(img.data[t_sel,0,0], channel_axis=2+t_offset, name=[f'{img_channel_names[0]}_{i}' for i in range(img.dims.S)])
                    else:
                        self.viewer.add_image(img.data[t_sel,0,0], rgb=True, name='RGB_image')
            else:
                self.viewer.add_image(img.data[t_sel,0,0], name=img_channel_names[0])

        elif img.dims.C > 1:
            self.viewer.add_image(img.data[t_sel,:,0], channel_axis=t_offset, name=img_channel_names)

        if self.output_folder is not None:
            scene_suffix = '' if num_scenes == 1 else f'_scene{self.spinbox_multi_image.value()}'
            mask_path = Path(self.output_folder).joinpath(image_path.stem + scene_suffix + '_mask.tif')
            if mask_path.exists():
                # use tifffile as skimage moves short time axes to the end
                mask = tifffile.imread(mask_path)
                self.viewer.add_labels(mask, name='mask')
                scene=None
                if self.spinbox_multi_image.isEnabled():
                    scene = self.spinbox_multi_image.value()
                props = load_props(self.output_folder, image_name, scene=scene)
                if props is not None:
                    self.add_table_props(props)

        return True

    def _on_click_select_file_folder(self):
        """Interactively select folder to analyze"""

        file_folder = Path(str(QFileDialog.getExistingDirectory(self, "Select Directory")))
        self.file_list.update_from_path(file_folder)

    def _on_click_select_output_folder (self):
        """Interactively select folder where to save results"""

        self.output_folder = Path(str(QFileDialog.getExistingDirectory(self, "Select Directory")))

    def _on_click_select_cellpose_model(self):
        """Interactively select cellpose model"""

        self.cellpose_model_path = QFileDialog.getOpenFileName(self, "Select model file")[0]
    
    def _on_select_file(self, current_item, previous_item):
        
        success = self.open_file()
        if not success:
            return False
        
    def _on_change_scene(self):

        self.open_file(first_time=False)

    def _on_click_select_options_file(self):
        """Interactively select cellpose model"""

        self.options_file_path = QFileDialog.getOpenFileName(self, "Select options file")[0]

    def _on_click_run_on_current(self):
        """Run cellpose on current image"""

        model_type = self.qcbox_model_choice.currentText()
        self.output_and_model_check(choose_output=False)

        image_path = self.file_list.folder_path.joinpath(self.file_list.currentItem().text())
        
        self.cellpose_model, diameter = self.get_cellpose_model(model_type=model_type)
        
        channel_to_segment, channel_helper, channel_analysis = self.get_channels_to_use()
        channel_analysis_names = [x.text() for x in self.qcbox_channel_analysis.selectedItems()]
        reg_props = [k.text() for k in self.check_props.selectedItems()]
        scene = self.spinbox_multi_image.value() if self.spinbox_multi_image.isEnabled() else None
        # for time series, only the currently displayed time point is analyzed
        time_point = self.viewer.dims.current_step[0] if self.num_timepoints > 1 else 0

        # run cellpose
        segmented, props = run_cellpose(
            image_path=image_path,
            scene=scene,
            cellpose_model=self.cellpose_model,
            output_path=self.output_folder,
            diameter=diameter,
            flow_threshold=self.flow_threshold.value(),
            cellprob_threshold=self.cellprob_threshold.value(),
            clear_border=self.check_clear_border.isChecked(),
            channel_to_segment=channel_to_segment,
            channel_helper=channel_helper,
            channel_measure=channel_analysis,
            channel_measure_names=channel_analysis_names,
            properties=reg_props,
            options_file=self.options_file_path,
            force_no_rgb=self.check_no_rgb.isChecked(),
            time_point=time_point,
        )

        self.viewer.layers.events.inserted.disconnect(self._on_change_layers)
        if self.num_timepoints > 1:
            # insert segmented plane in mask stack
            stack_shape = (self.num_timepoints, *segmented[0].shape)
            if ('mask' in self.viewer.layers) and (self.viewer.layers['mask'].data.shape == stack_shape):
                mask_layer = self.viewer.layers['mask']
                mask_layer.data[time_point] = segmented[0]
                mask_layer.refresh()
            else:
                mask = np.zeros(stack_shape, dtype=segmented[0].dtype)
                mask[time_point] = segmented[0]
                self.viewer.add_labels(mask, name='mask')
        else:
            self.viewer.add_labels(segmented, name='mask')

        if len(reg_props) > 0:
            self.add_table_props(props)
        
        self.viewer.layers.events.inserted.connect(self._on_change_layers)

    def _on_click_run_on_folder(self):
        """Run cellpose on all images in folder"""

        model_type = self.qcbox_model_choice.currentText()
        self.output_and_model_check()
        
        file_list = [self.file_list.item(x).text() for x in range(self.file_list.count())]
        file_list = [f for f in file_list if f[0] != '.']
        file_list = [self.file_list.folder_path.joinpath(x) for x in file_list]
        file_list = [f for f in file_list if f.is_file()]

        file_list_partition = []
        scene_list_partition = None
        for f in file_list:
            if self.spinbox_multi_image.isEnabled():
                if scene_list_partition is None:
                    scene_list_partition = []
                num_scenes = get_scenes(f)
                for s in range(num_scenes):
                    file_list_partition.append(f)
                    scene_list_partition.append(s)
            else:
                file_list_partition.append(f)
            
        n = self.spinbox_batch_size.value()
        file_list_partition = [file_list_partition[i:i + n] for i in range(0, len(file_list_partition), n)]
        if scene_list_partition is not None:
            scene_list_partition = [scene_list_partition[i:i + n] for i in range(0, len(scene_list_partition), n)]
        else:
            scene_list_partition = [None]*len(file_list_partition)

        self.cellpose_model, diameter = self.get_cellpose_model(model_type=model_type)

        channel_to_segment, channel_helper, channel_analysis = self.get_channels_to_use()
        channel_analysis_names = [x.text() for x in self.qcbox_channel_analysis.selectedItems()]
        reg_props = [k.text() for k in self.check_props.selectedItems()]

        for file, scene in zip(file_list_partition, scene_list_partition):
            _, _ = run_cellpose(
                image_path=file,
                scene=scene,
                cellpose_model=self.cellpose_model,
                output_path=self.output_folder,
                diameter=diameter,
                flow_threshold=self.flow_threshold.value(),
                cellprob_threshold=self.cellprob_threshold.value(),
                clear_border=self.check_clear_border.isChecked(),
                channel_to_segment=channel_to_segment,
                channel_helper=channel_helper,
                channel_measure=channel_analysis,
                channel_measure_names=channel_analysis_names,
                properties=reg_props,
                options_file=self.options_file_path,
                force_no_rgb=self.check_no_rgb.isChecked(),
                time_point=None,
            )

        self._on_click_load_summary()

    def get_channels_to_use(self):
        """Translate selected channels in QCombox into indices.
        As the first choice is None, channels are already incremented by one
        as expected by cellpose"""
        
        channel_to_segment = 0
        channel_helper = 0
        channel_analysis = None
        if self.qcbox_channel_to_segment.currentText() != 'None':
            channel_to_segment = self.qcbox_channel_to_segment.currentIndex()
        if self.qcbox_channel_helper.currentText() != 'None':
            channel_helper = self.qcbox_channel_helper.currentIndex()
        if len(self.qcbox_channel_analysis.selectedItems()) > 0:
            channel_analysis = [x.row() for x in self.qcbox_channel_analysis.selectedIndexes()]
        
        return channel_to_segment, channel_helper, channel_analysis

    def output_and_model_check(self, choose_output=True):
        """Check if output folder and model are set"""

        model_type = self.qcbox_model_choice.currentText()
        if (self.output_folder is None) and (choose_output):
            self._on_click_select_output_folder()
        if (self.cellpose_model_path is None) and (model_type == 'custom'):
            self._on_click_select_cellpose_model()

    def get_cellpose_model(self, model_type):
        """Get cellpose model. For non-custom model provide a model name
        in model_type. For custom models the returned diameter is None, otherwise
        it is the GUI value."""

        diameter = None
        if self.qcbox_model_choice.currentText() == 'custom':
            cellpose_model = models.CellposeModel(
                gpu=self.check_usegpu.isChecked(),
                pretrained_model=self.cellpose_model_path)
        else:
            if __cp_version__ < 4:
                cellpose_model = models.CellposeModel(
                    gpu=self.check_usegpu.isChecked(),
                    model_type=model_type)
            else:
                cellpose_model = models.CellposeModel(
                    gpu=self.check_usegpu.isChecked(),
                    pretrained_model=model_type)
            diameter = self.spinbox_diameter.value()
        
        return cellpose_model, diameter

    def _on_change_layers(self, event=None):
        """Update layers lists in comboxes when an image layer is added"""

        # other layers (e.g. masks) don't change channels, and rebuilding the
        # lists would lose the selected channels
        if (event is not None) and not isinstance(event.value, Image):
            return

        self.qcbox_channel_to_segment.clear()
        self.qcbox_channel_to_segment.addItems(['None']+[x.name for x in self.viewer.layers if isinstance(x, Image)])
        self.qcbox_channel_helper.clear()
        self.qcbox_channel_helper.addItems(['None']+[x.name for x in self.viewer.layers if isinstance(x, Image)])
        self.qcbox_channel_analysis.clear()
        self.qcbox_channel_analysis.addItems([x.name for x in self.viewer.layers if isinstance(x, Image)])

    def _on_click_load_summary(self):
        """Load summary from folder"""

        self.allprops = load_allprops(self.output_folder)
        if self.allprops is None:
            return
            
        prop_names = list(self.allprops.columns)
        self.choose_filtering_prop.addItems(prop_names)
        self.summary_props_to_plot1.addItems(prop_names)
        self.summary_props_to_plot2.addItems(prop_names)
        self.choose_filtering_prop.setCurrentIndex(0)

        filtering_props = self.choose_filtering_prop.currentText()
        if filtering_props != '':
            props = self.allprops[
                (self.allprops[filtering_props] < self.filterprop_max_slider.value) &
                (self.allprops[filtering_props] > self.filterprop_min_slider.value)
            ]
            prop_names = []
            if self.summary_props_to_plot1.currentText() != '':
                prop_names.append(self.summary_props_to_plot1.currentText())
            if self.summary_props_to_plot2.currentText() != '':
                prop_names.append(self.summary_props_to_plot2.currentText())

            for ind, p in enumerate(prop_names):
                self.sc_sum.ax[0,ind].clear()
                self.sc_sum.ax[0,ind].hist(props[p], rwidth=0.85)
                self.sc_sum.ax[0,ind].figure.canvas.draw()
                self.sc_sum.ax[0,ind].tick_params(colors='black',labelsize=12)
                self.sc_sum.ax[0,ind].set_title(p, fontsize=15, color='black')

    def _on_change_modeltype(self):
        "if selecting non-custom model, show diameter box"

        if self.qcbox_model_choice.currentText() != 'custom':
            self.diameter_label.setVisible(True)
            self.spinbox_diameter.setVisible(True)
        else:
            self.diameter_label.setVisible(False)
            self.spinbox_diameter.setVisible(False)
        
    def add_table_props(self, props):
        """Add table with properties of segmented cells"""

        # for time series, labels are not unique across planes and can't be used as layer properties
        if 'time_point' not in props:
            self.viewer.layers['mask'].properties = props
        if self.props_table is None:
            self.props_table = Table(name="Results Table")
            self._properties_layout.addWidget(self.props_table.native)
            self.props_table.value = props
            self.props_table.read_only = True
            self.props_table.native.clicked.connect(self.clicked_table)

        else:
            self.props_table.value = props

        prop_names = self.props_table.column_headers#list(self.props_table.get_content().keys())
        self.props_to_plot1.addItems(prop_names)
        self.props_to_plot2.addItems(prop_names)
        for i in range(np.min([len(prop_names),1])):#range(len(prop_names)):
            self.sc.ax[0,i].clear()
            self.sc.ax[0,i].hist(props[prop_names[i]], rwidth=0.85)
            self.sc.ax[0,i].figure.canvas.draw()
            self.sc.ax[0,i].tick_params(colors='black',labelsize=12)
            self.sc.ax[0,i].set_title(prop_names[i], fontsize=15, color='black')

    def _on_choose_props_to_plot(self):
        """Update histograms when selected properties are changed"""

        prop_names = []
        if self.props_to_plot1.currentText() != '':
            prop_names.append(self.props_to_plot1.currentText())
        if self.props_to_plot2.currentText() != '':
            prop_names.append(self.props_to_plot2.currentText())

        for ind, p in enumerate(prop_names):
            self.sc.ax[0,ind].clear()
            self.sc.ax[0,ind].hist(self.props_table[p], rwidth=0.85)
            self.sc.ax[0,ind].figure.canvas.draw()
            self.sc.ax[0,ind].tick_params(colors='black',labelsize=12)
            self.sc.ax[0,ind].set_title(p, fontsize=15, color='black')        

    def _on_update_filtering_sliders(self):
        """Update filtering sliders and display when filtering property is changed"""

        if self.allprops is None:
            self._on_click_load_summary()
        filtering_props = self.choose_filtering_prop.currentText()
        
        if filtering_props!='':

            min_val = self.allprops[filtering_props].min()
            max_val = self.allprops[filtering_props].max()

            self.filterprop_min_slider.min = min_val
            self.filterprop_min_slider.max = max_val
            self.filterprop_min_slider.value = min_val

            self.filterprop_max_slider.min = min_val
            self.filterprop_max_slider.max = max_val
            # stay within range, also if all values are identical
            self.filterprop_max_slider.value = min_val + 0.99 * (max_val - min_val)

            self.update_filterprop()
        

    def clicked_table(self, event):
        """Highlight label selected in table"""

        labels_layer = self.viewer.layers['mask']
        row = self.props_table.native.currentRow()
        if "label" in self.props_table.column_headers:
            label = int(self.props_table["label"][row])
        else:
            # If the label column is not present, use the row index
            # plus one to account for zero-based indexing
            label = np.unique(labels_layer.data)[row+1]
        if "time_point" in self.props_table.column_headers:
            self.viewer.dims.set_current_step(0, int(self.props_table["time_point"][row]))
        labels_layer.selected_label = label


    def update_filterprop(self, value=None):
        """Update filterprop plot"""

        if self.allprops is None:
            self._on_click_load_summary()
        else:
            filtering_props = self.choose_filtering_prop.currentText()
            if filtering_props != '':
                props = self.allprops[
                    (self.allprops[filtering_props] < self.filterprop_max_slider.value) &
                    (self.allprops[filtering_props] > self.filterprop_min_slider.value)
                ]
                prop_names = []
                if self.summary_props_to_plot1.currentText() != '':
                    prop_names.append(self.summary_props_to_plot1.currentText())
                if self.summary_props_to_plot2.currentText() != '':
                    prop_names.append(self.summary_props_to_plot2.currentText())

                for ind, p in enumerate(prop_names):
                    self.sc_sum.ax[0,ind].clear()
                    self.sc_sum.ax[0,ind].hist(props[prop_names[ind]], rwidth=0.85)
                    self.sc_sum.ax[0,ind].figure.canvas.draw()
                    self.sc_sum.ax[0,ind].tick_params(colors='black',labelsize=12)
                    self.sc_sum.ax[0,ind].set_title(prop_names[ind], fontsize=15, color='black')

            # create a mask with only the filtered labels
        if 'mask' in self.viewer.layers:
            labels_layer = self.viewer.layers['mask']
            filtering_props = self.choose_filtering_prop.currentText()
            current_props = self.props_table.to_dataframe()
            if 'label' not in current_props:
                current_props['label'] = np.arange(1, labels_layer.data.max()+1)
            filtered_props = current_props[
                (current_props[filtering_props] < self.filterprop_max_slider.value) &
                (current_props[filtering_props] > self.filterprop_min_slider.value)
            ]
            if 'time_point' in filtered_props:
                # labels are defined plane-wise for time series
                new_mask = np.zeros_like(labels_layer.data)
                for t, props_t in filtered_props.groupby('time_point'):
                    t = int(t)
                    new_mask[t] =np.isin(labels_layer.data[t], props_t['label'].values)*labels_layer.data[t]
            else:
                filtered_labels = filtered_props['label'].values
                new_mask = np.isin(labels_layer.data, filtered_labels)*labels_layer.data
            if 'filtered_mask' in self.viewer.layers:
                self.viewer.layers.remove('filtered_mask')
            self.viewer.add_labels(new_mask, name='filtered_mask')


class VHGroup():
    """Group box with specific layout.

    Parameters
    ----------
    name: str
        Name of the group box
    orientation: str
        'V' for vertical, 'H' for horizontal, 'G' for grid
    """

    def __init__(self, name, orientation='V'):
        self.gbox = QGroupBox(name)
        if orientation=='V':
            self.glayout = QVBoxLayout()
        elif orientation=='H':
            self.glayout = QHBoxLayout()
        elif orientation=='G':
            self.glayout = QGridLayout()
        else:
            raise Exception(f"Unknown orientation {orientation}") 

        self.gbox.setLayout(self.glayout)

class MplCanvas(FigureCanvasQTAgg):
    """Matplotlib QT canvas for grid of plots.
    
    Parameters
    ----------
    col: int
        number of columns
    row: int
        number of rows
    width: int
        width of the canvas
    height: int
        height of the canvas
    dpi: int
        dpi of the canvas
    """

    def __init__(self, parent=None, col=1, row=1, width=6, height=4, dpi=100):
        self.ax=np.array([[None]*col]*row)
        fig = Figure(figsize=(width, height), dpi=dpi, facecolor='white')
        count = 1
        for i in range(row):
            for j in range(col):
                self.ax[i,j] = fig.add_subplot(row, col, count)
                count+=1
        super(MplCanvas, self).__init__(fig)