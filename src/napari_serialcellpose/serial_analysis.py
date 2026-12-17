from os import name
from pathlib import Path
import warnings
import skimage.io
import skimage.segmentation
import tifffile
from skimage.measure import regionprops_table as sk_regionprops_table
import pandas as pd
import numpy as np
from bioio import BioImage
import yaml

from .utils import get_cp_version
__cp_version__ = get_cp_version()

def run_cellpose(image_path, scene, cellpose_model, output_path, scaling_factor=1,
                 diameter=None, flow_threshold=0.4, cellprob_threshold=0.0,
                 clear_border=True, channel_to_segment=0, channel_helper=0,
                 channel_measure=None, channel_measure_names=None, properties=None,
                 options_file=None, force_no_rgb=False, time_point=0):
    """Run cellpose on image.
    
    Parameters
    ----------
    image_path : str or Path or list of str or Path
        path to image
    scene : int, or list of ints, default None
        index of scene(s) to process
    cellpose_model : cellpose model instance
    output_path : str or Path
        path to output folder
    scaling_factor : int
        scaling factor for image (not implemented)
    diameter : int
        diameter of cells to segment, only useful for native cellpose models
    flow_threshold : float
        cellpose setting: maximum allowed error of the flows for each mask
    cellprob_threshold : float
        cellpose setting: pixels greater than the cellprob_threshold are used to run dynamics and determine ROIs
    clear_border : bool
        remove cells touching border
    channel_to_segment : int, default 0
        index of channel to segment, if image is multi-channel
        for historical reasons, channel index is 1-indexed; 0 means single-channel image
    channel_helper : int, default 0
        index of helper nucleus channel for models using both cell and nucleus channels
        for historical reasons, channel index is 1-indexed; 0 means single-channel image
    channel_measure: int or list of int, default None
        index of channel(s) in which to measure intensity
        this channel is different from the segmentation and helper channels and is 0-indexed
    channel_measure_names: list of str, default None
        names of channel(s) in which to measure intensity
    properties = list of str, default None
        list of types of properties to compute. Any of 'intensity', 'perimeter', 'shape', 'position', 'moments'
    options_file: str or Path, default None
        path to yaml options file for cellpose
    force_no_rgb: bool, default False
        if image is RGB convert it to multi-channel
    time_point: int, default 0
        index of time point to process. If None, all time points are processed,
        masks of time series are saved as stacks and properties are computed
        plane-wise with an additional 'time_point' column

    Returns
    -------
    cellpose_output : list of arrays
        list of segmented images (stacks for time series if time_point is None)
    props : pandas dataframe
        properties of segmented cells for the last analyzed image
    """

    if isinstance(image_path, list) and isinstance(scene, list):
        if len(image_path) != len(scene):
            raise ValueError('if image_path and scene are both lists, they must have the same length')
    if not isinstance(image_path, list):
        image_path = [image_path]

    if scene is not None and not isinstance(scene, list):
        # if a single value is provided, it should be applied to all images
        scene = [scene] * len(image_path)

    scene_iterator = scene
    if scene is None:
        scene_iterator = [None]*len(image_path)

    if properties is None:
        properties = []

    channels = [0, 0]
    #bioimage = [BioImage(x) for x in image_path]
    bioimage = []
    for impath, sc in zip(image_path, scene_iterator):
        bim = BioImage(impath)
        if sc is not None:
            bim.set_scene(sc)
        bioimage.append(bim)
    img = bioimage[0]

    # list of planes to process as (image index, time point) and corresponding data
    planes = []
    planes_data = []
    for ind, bim in enumerate(bioimage):
        bim_data = bim.data
        time_points = range(bim.dims.T) if time_point is None else [time_point]
        for t in time_points:
            planes.append((ind, t))
            planes_data.append(bim_data[t])
    image_measure = [None]*len(planes)

    if img.dims.C == 1:
        if 'S' not in img.dims.order:
            image = [pl[0,0] for pl in planes_data]
            channels = [0, 0]
            if channel_measure is not None:
                image_measure = [pl[0,0][:,:,np.newaxis] for pl in planes_data]

        else:
            if img.dims.S == 1:
                image = [pl[0,0] for pl in planes_data]
                channels = [0, 0]
                if channel_measure is not None:
                    image_measure = [pl[0,0][:,:,np.newaxis] for pl in planes_data]

            else:
                image = [pl[0,0] for pl in planes_data]
                if force_no_rgb:
                    if channel_helper == 0:
                        channel_to_segment = [0, np.max([0,channel_to_segment-1])]
                        image = [im[:,:,channel_to_segment] for im in image]
                        image = [np.moveaxis(im, -1, 0) for im in image]
                        channels = [0, 0]
                    else:
                        channel_to_segment = np.max([0,channel_to_segment-1])
                        channel_helper = np.max([0,channel_helper-1])
                        im1 = [image[i][:,:,channel_to_segment] for i in range(len(image))]
                        im2 = [image[i][:,:,channel_helper] for i in range(len(image))]
                        image = [np.stack([im1[i], im2[i]], axis=0) for i in range(len(im1))]
                        channels = [1, 2]

                    if channel_measure is not None:
                        if isinstance(channel_measure, int):
                            channel_measure = [channel_measure]
                        #    image_measure = [bim.data[0,0,0,:,:,channel_measure] for bim in bioimage]
                        #else:
                        image_measure = [np.stack(pl[0,0,:,:,channel_measure], axis=2) for pl in planes_data]
                else:
                    image = [skimage.color.rgb2gray(im[:,:,0:3]) for im in image]
                    image = [skimage.util.img_as_ubyte(im) for im in image]
                    channels = [0, 0]
                    if channel_measure is not None:
                        image_measure = [x[:,:,np.newaxis] for x in image]
                
    elif img.dims.C > 1:
        if channel_helper == 0:
                
            image = [pl[np.max([0,channel_to_segment-1]), 0] for pl in planes_data]
            channels = [0, 0]
        else:

            im1 = [pl[np.max([0,channel_to_segment-1]), 0] for pl in planes_data]
            im2 = [pl[np.max([0,channel_helper-1]), 0] for pl in planes_data]
            image = [np.stack([im1[i], im2[i]], axis=0) for i in range(len(im1))]
            channels = [1, 2]

        if channel_measure is not None:
            if isinstance(channel_measure, int):
                image_measure = [pl[channel_measure, 0] for pl in planes_data]
            else:
                image_measure = [pl[channel_measure, 0] for pl in planes_data]
                image_measure = [np.moveaxis(im, 0, -1) for im in image_measure]

    for i in range(len(image)):
        if scaling_factor != 1:
            image[i] = image[i][::scaling_factor, ::scaling_factor]
    # handle yaml options file
    default_options = {'diameter': diameter, 'flow_threshold': flow_threshold, 'cellprob_threshold': cellprob_threshold}
    options_yml = {}
    if options_file is not None:
        with open(options_file) as file:
            options_yml = yaml.load(file, Loader=yaml.FullLoader)
        list_of_cellpose_options = cellpose_model.eval.__code__.co_varnames
        for k in options_yml.keys():
            if k not in list_of_cellpose_options:
                raise ValueError(f'options file contains key {k} which is not in cellpose model')
    merged_options = {**default_options, **options_yml}

    if __cp_version__ > 3:
        cellpose_output = cellpose_model.eval(
            image,**merged_options
    )
    else:
        channel_axis = 0
        cellpose_output = cellpose_model.eval(
            image, channels=channels, channel_axis=channel_axis,
            **merged_options
        )
    cellpose_output = cellpose_output[0]

    if clear_border is True:

        cellpose_output = [skimage.segmentation.clear_border(im) for im in cellpose_output]
        cellpose_output = [skimage.segmentation.relabel_sequential(im)[0] for im in cellpose_output]
    
    # compute properties and save output for each image
    output = []
    for ind, (p, s) in enumerate(zip(image_path, scene_iterator)):
        plane_inds = [i for i, (im_ind, _) in enumerate(planes) if im_ind == ind]
        num_timepoints = bioimage[ind].dims.T
        time_series = num_timepoints > 1

        # for time series, labels are needed to identify objects plane-wise
        image_properties = properties
        if time_series and len(properties) > 0 and 'label' not in properties:
            image_properties = ['label'] + properties

        props=None
        if len(properties) > 0:
            props = []
            for i in plane_inds:
                plane_props = compute_props(
                        label_image=cellpose_output[i],
                        intensity_image=image_measure[i],
                        properties=image_properties,
                        channel_names=channel_measure_names
                        )
                if time_series:
                    plane_props.insert(0, 'time_point', planes[i][1])
                props.append(plane_props)
            props = pd.concat(props, ignore_index=True)

        if time_series and time_point is None:
            mask = np.stack([cellpose_output[i] for i in plane_inds], axis=0)
        else:
            mask = cellpose_output[plane_inds[0]]
        output.append(mask)

        if output_path is not None:
            output_path = Path(output_path)
            scene_suffix = '' if scene is None else f'_scene{s}'
            save_path = output_path.joinpath(p.stem + scene_suffix + '_mask.tif')
            props_to_save = props
            if not time_series:
                skimage.io.imsave(save_path, mask, check_contrast=False)
            elif time_point is None:
                tifffile.imwrite(save_path, mask, photometric='minisblack')
            else:
                # single time point of a time series: update existing results
                mask_stack = insert_plane(save_path, mask, time_point, num_timepoints)
                tifffile.imwrite(save_path, mask_stack, photometric='minisblack')
                if props is not None:
                    old_props = load_props(output_path, p, scene=s)
                    if (old_props is not None) and ('time_point' in old_props):
                        old_props = old_props[old_props['time_point'] != time_point]
                        props_to_save = pd.concat([old_props, props], ignore_index=True)
                        props_to_save = props_to_save.sort_values('time_point', kind='stable')
            if props_to_save is not None:
                save_props(props_to_save, output_path, p, scene=s)

    return output, props


def insert_plane(mask_path, mask, time_point, num_timepoints):
    """Insert a 2D mask in the stack of masks saved at mask_path. If no
    compatible stack exists, an empty stack is created.

    Parameters
    ----------
    mask_path : str or Path
        path to saved mask stack
    mask : array
        2D mask to insert
    time_point : int
        index of time point where to insert mask
    num_timepoints : int
        number of time points in the time series

    Returns
    -------
    mask_stack : array
        stack of masks with inserted plane
    """

    mask_stack = None
    if Path(mask_path).exists():
        mask_stack = tifffile.imread(mask_path)
        if mask_stack.shape != (num_timepoints, *mask.shape):
            mask_stack = None
    if mask_stack is None:
        mask_stack = np.zeros((num_timepoints, *mask.shape), dtype=mask.dtype)
    mask_stack[time_point] = mask

    return mask_stack


def compute_props(
    label_image, intensity_image, output_path=None,
    image_name=None, scene=None, properties=None, channel_names=None):
    """Compute properties of segmented image.

    Parameters
    ----------
    label_image : array
        image with labeled cells
    intensity_image : array
        image with intensity values
    output_path : str or Path
        path to output folder
    image_name : str or Path
        either path to image or image name
    scene : int, default None
        index of scene
    properties = list of str, default None
        list of types of properties to compute. Any of 'intensity', 'perimeter', 'shape', 'position', 'moments'
    channel_names: list of str, default None
        names of channel(s) in which to measure intensity
    """

    if properties is None:
        properties = []

    if intensity_image is None:
        # check if 'intensity' appears in any property
        if any(['intensity' in prop for prop in properties]):
            warnings.warn("Computing intensity features but no intensity image provided. Result will be zero.")
        intensity_image = np.zeros(label_image.shape)[:,:,np.newaxis]

    props = sk_regionprops_table(label_image=label_image, intensity_image=intensity_image,
                                 properties=properties)
    props = pd.DataFrame(props)
    for x in ['intensity_max', 'intensity_mean', 'intensity_min']:
        if x in properties:
            if channel_names is not None:
                for ind, c in enumerate(channel_names):
                    props.rename(
                        columns={f'{x}-{ind}': f'{x}-{c}'}, inplace=True)

    if (image_name is not None) and (output_path is not None):
        save_props(props, output_path, image_name, scene=scene)

    return props


def save_props(props, output_path, image_name, scene=None):
    """Save properties table in the tables subfolder of output_path.

    Parameters
    ----------
    props : pandas dataframe
        properties of segmented cells
    output_path : str or Path
        path to output folder
    image_name : str or Path
        either path to image or image name
    scene : int, default None
        index of scene
    """

    image_name = Path(image_name)
    output_path = Path(output_path).joinpath('tables')
    if not output_path.exists():
        output_path.mkdir(parents=True)

    scene_suffix = '' if scene is None else f'_scene{scene}'
    name = output_path.joinpath(image_name.stem + scene_suffix + '_props.csv')
    props.to_csv(name, index=False)


def load_props(output_path, image_name, scene=None):
    """Load properties for an analyzed image.
    
    Parameters
    ----------
    output_path : str or Path
        path to output folder
    image_name : str or Path
        either path to image or image name
    scene : int, default None
        index of scene

    Returns
    -------
    props : pandas dataframe
        properties of segmented cells
    """

    # get file name
    image_name = Path(image_name)
    output_path = Path(output_path).joinpath('tables')

    # load properties
    scene_suffix = '' if scene is None else f'_scene{scene}'
    props_path = Path(output_path).joinpath(image_name.stem + scene_suffix + '_props.csv')
    props=None
    if props_path.exists():
        props = pd.read_csv(props_path)

    return props

def load_allprops(output_path):
    """Load all properties files for a given folder.
    
    Parameters
    ----------
    output_path : str or Path
        path to output folder

    Returns
    -------
    all_props : pandas dataframe
        properties of segmented cells in all images
    
    """

    # get file name
    output_path = Path(output_path).joinpath('tables')
    if not output_path.exists():
        return None
    table_names = sorted(output_path.glob('*_props.csv'))
    
    all_props = []
    for p in table_names:
        props = pd.read_csv(p)
        props['name'] = p.stem
        if 'scene' in p.stem:
            props['image_name'] = p.stem.split('_scene')[0]
            props['scene'] = int(p.stem.split('_scene')[1].split('_')[0])
        all_props.append(props)
    all_props = pd.concat(all_props)

    all_props.to_csv(output_path.joinpath('summary.csv'), index=False)

    return all_props

def get_scenes(image_path):
    """Get number of scenes in a bioimage file.
    
    Parameters
    ----------
    image_path : str or Path
        path to image

    Returns
    -------
    num_scenes : int
        number of scenes in image
    """

    img = BioImage(image_path)
    num_scenes = len(img.scenes)
    
    return num_scenes

