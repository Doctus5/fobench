"""File managing the different fibre optic sensing formats.

:Authors:
    - Sergio Diaz-Meza
    - Jonas Pätzel

:Contributors:
    - Christopher Wollin

"""

import os
import json
import nptdms as tdms
import logging
import copy
from nptdms.log import log_manager
log_manager.set_level(logging.ERROR)
import h5py as h5
import numpy as np
from tqdm import tqdm
import pickle as pkl

from obspy.core import UTCDateTime as UTC
from fobench.core.tools import utils

def read_data(filepath: str = None, company: str = None, range_ch: int|list|np.ndarray = None,
              format: str = None, load_data: bool = True,
              show_progress: bool = True, storage_opts = None):
    """
    Function to read out the data of various data formats.

    Parameters
    ----------
    filepath : str
        Path to file to read.
    company : str
        Interrogator manufacturer, one of :data:`~fobench.core.tools.utils.COMPANIES`.
        See :doc:`/getting_started/formats` for the supported formats.
    range_ch : int or tuple(int, int) or np.array
            Range of channels to load. If one single number (``int``), it is one single channel.
            If ``tuple`` is then interpreted as a (start, end) channels.
            If ``list`` or ``np.array``, it is the specific set of channels to load.
    format : str, optional
        Format specifier.
    load_data : bool
        If ``False``, only metadata is loaded.
    show_progress : True
        Show progress bar when loading data.
    storage_opts : dict, optional
        Keyword arguments passed to :class:`~s3fs.core.S3FileSystem`, e.g. credentials
        (``key``, ``secret``), ``endpoint_url`` or ``anon``. Only used when
        ``filepath`` is an ``"s3://"`` path, ignored for local files.

    Returns
    -------
    attributes : dict
        Dictionary holding all data and metadata

    Raises
    ------
    ValueError
        Unknown company or file format not supported for the passed company.
    """

    utils.check_company_format(company, format)

    # option for reading S3 stored files. The check of instance is necessary because the remote file not necessary starts with...
    if isinstance(filepath, str) and filepath.startswith("s3://"):

        return s3_file(filepath, company, range_ch=range_ch, format=format, load_data=load_data,
                        show_progress=show_progress, storage_opts=storage_opts)
    file_size = os.path.getsize(filepath) if isinstance(filepath, (str, os.PathLike)) else filepath.size
    template = None

    if format == "tdms" and company == "silixa": # Silixa TDMS

        pbar = tqdm(total=1, leave=True, desc="Reading Silixa TDMS file", disable=not show_progress)
        file_file = tdms.TdmsFile.read_metadata(filepath) # before it was tdms.TdmsFile.read()
        template = None
        properties = file_file.properties
        dataset = None
        measurement = file_file["Measurement"]
        tdms_chan = measurement.channels()
        channels = np.asarray([int(chan.name) for chan in tdms_chan], dtype=int)
        channels, data_range = __channel_selection__(range_ch, channels)

        # loading of the data conditioned. Old way
        # data_range = None if range_ch is None else list(channels)
        # data = __data__(measurement, format, company, data_range) if load_data else None

        # new way
        data = __tdms_biReader__(filepath, file_file, data_range) if load_data else None

        fiber = properties["name"].split("_")[0]
        sampling_rate = properties["SamplingFrequency[Hz]"]
        o_sampling_rate = sampling_rate
        dt = 1/sampling_rate
        start_time = UTC(properties["ISO8601 Timestamp"])
        n_samples = len(tdms_chan[0])
        end_time = UTC(start_time + (n_samples-1)*dt)
        spatial_interval = properties["SpatialResolution[m]"]
        time_length = end_time - start_time
        gauge_length = properties["GaugeLength"]
        channel_offset = properties["OffsetLength"]
        units = "counts"
        conv_factor = None # conversion factor if given explicitly

    elif (format == "h5" or format == "hdf5") and company == "silixa": # Silixa HDF5

        pbar = tqdm(total=1, leave=True, desc="Reading Silixa HDF5 file", disable=not show_progress)

        with h5.File(filepath,"r") as file_file:

            template = None
            properties = {}
            instrument = file_file.keys()
            dataset = file_file["Acquisition"]["Raw[0]"]["RawData"]

            # load of all hidden properties
            for vv in list(file_file["Acquisition"].attrs): properties[vv] = file_file["Acquisition"].attrs[vv]  #mandatory!!
            for vv in list(file_file["Acquisition"]["Custom"].attrs): properties[vv] = file_file["Acquisition"]["Custom"].attrs[vv]  #optional
            for vv in list(file_file["Acquisition"]["Custom"]["AdvancedUserSettings"].attrs): properties[vv] = file_file["Acquisition"]["Custom"]["AdvancedUserSettings"].attrs[vv]  #mandatory!!
            for vv in list(file_file["Acquisition"]["Custom"]["SystemInformation"]["Chassis"].attrs): properties[vv] = file_file["Acquisition"]["Custom"]["SystemInformation"]["Chassis"].attrs[vv]  #optional
            for vv in list(file_file["Acquisition"]["Custom"]["SystemInformation"]["Devices0"].attrs): properties[vv] = file_file["Acquisition"]["Custom"]["SystemInformation"]["Devices0"].attrs[vv]  #optional
            for vv in list(file_file["Acquisition"]["Custom"]["SystemInformation"]["Devices1"].attrs): properties[vv] = file_file["Acquisition"]["Custom"]["SystemInformation"]["Devices1"].attrs[vv]  #optional
            for vv in list(file_file["Acquisition"]["Custom"]["SystemInformation"]["Devices2"].attrs): properties[vv] = file_file["Acquisition"]["Custom"]["SystemInformation"]["Devices2"].attrs[vv]  #optional
            for vv in list(file_file["Acquisition"]["Custom"]["SystemInformation"]["GPS"].attrs): properties[vv] = file_file["Acquisition"]["Custom"]["SystemInformation"]["GPS"].attrs[vv]  #mandatory
            for vv in list(file_file["Acquisition"]["Custom"]["SystemInformation"]["OSVersion"].attrs): properties[vv] = file_file["Acquisition"]["Custom"]["SystemInformation"]["OSVersion"].attrs[vv]  #optional/mandatory
            for vv in list(file_file["Acquisition"]["Custom"]["SystemInformation"]["ProcessingUnit"].attrs): properties[vv] = file_file["Acquisition"]["Custom"]["SystemInformation"]["ProcessingUnit"].attrs[vv]  #optional
            for vv in list(file_file["Acquisition"]["Custom"]["SystemSettings"].attrs): properties[vv] = file_file["Acquisition"]["Custom"]["SystemSettings"].attrs[vv]  #mandatory!!
            for vv in list(file_file["Acquisition"]["Custom"]["UserSettings"].attrs): properties[vv] = file_file["Acquisition"]["Custom"]["UserSettings"].attrs[vv]  #mandatory!!
            for vv in list(file_file["Acquisition"]["Raw[0]"].attrs): properties[vv] = file_file["Acquisition"]["Raw[0]"].attrs[vv]  #mandatory!!
            for vv in list(file_file["Acquisition"]["Raw[0]"]["RawData"].attrs): properties[vv] = file_file["Acquisition"]["Raw[0]"]["RawData"].attrs[vv]  #optional
            for vv in list(file_file["Acquisition"]["Raw[0]"]["RawDataTime"].attrs): properties[vv] = file_file["Acquisition"]["Raw[0]"]["RawDataTime"].attrs[vv]  #optional

            channels = np.arange(properties["NumberOfLoci"], dtype=int)
            channels, data_range = __channel_selection__(range_ch, channels)
            # loading the data conditioned

            # data loading
            # data = None
            # if load_data:
            #     data = __h5_biReader__(filepath, dataset, data_range, copy_data=True)
            #     if data is None:
            #         data = __data__(dataset, format, company, data_range)
            data = __data__(dataset, format, company, data_range) if load_data else None
            fiber = properties["FibreType"]
            sampling_rate = properties["OutputDataRate"]
            o_sampling_rate = sampling_rate
            dt = 1/sampling_rate
            start_time = UTC(properties["PartStartTime"])
            end_time = UTC(start_time + (properties["Count"]-1)*dt)
            spatial_interval = properties["SpatialResolution"]
            time_length = end_time - start_time
            n_samples = properties["Count"]
            gauge_length = properties["GaugeLength"]
            channel_offset = abs(properties["PreTriggerSamples"])
            units = "counts"
            conv_factor = None # conversion factor if given explicitly

    # Required checking! Contact providers! TEST!
    elif (format == "h5" or format == "hdf5") and company == "febus": # FEBUS HDF5

        pbar = tqdm(total=1, leave=True, desc="Reading Febus HDF5 file", disable=not show_progress)

        with h5.File(filepath,"r") as file_file:

            instrument = list(file_file.keys())[0]
            template = None
            properties = dict(file_file[instrument]["Source1"]["Zone1"].attrs)
            fiber = "febus" # VARIABLE TO CHANGE FOR REAL NAME EXTRACTION
            measure_type = list(file_file[instrument]["Source1"]["Zone1"].keys())[0]
            dataset = file_file[instrument]["Source1"]["Zone1"][measure_type]
            channels = np.arange(dataset.shape[2], dtype=int)
            channels, data_range = __channel_selection__(range_ch, channels)
            # loading the data conditioned
            #LAG = properties["BlockOverlap"][0] # 201 is standard. How much the data is repeated in batches.
            sampling_rate = 1/(properties["Spacing"][1]*1e-3)
            o_sampling_rate = sampling_rate
            dt = 1/sampling_rate
            SEMILAG = properties["BlockRate"][0]*1e-3 if getattr(properties["BlockRate"], "size", 0) == 1 else properties["BlockRate"]*1e-3 # unpacking values if is inside list.
            SEMILAG = int(np.round((1/SEMILAG) / dt))

            # data loading
            # data = None
            # if load_data:
            #     data = __h5_biReader__(filepath, dataset, data_range, copy_data=True)
            #     if data is None:
            #         data = __data__(dataset, format, company, data_range)
            data = __data__(dataset, format, company, data_range, SEMILAG) if load_data else None
            start_time = UTC(file_file[instrument]["Source1"]["time"][0]) #Time is retaken to correct for LAG.
            end_time = UTC(file_file[instrument]["Source1"]["time"][-1]) + (dt * SEMILAG)
            spatial_interval = properties["Spacing"][0]
            time_length = end_time - start_time
            n_samples = int(time_length/dt) # check!
            gauge_length = properties["GaugeLength"][0] # CHECK THIS!!
            channel_offset = 0 # FIX THIS!!
            units = "counts"
            conv_factor = None # conversion factor if given explicitly

    elif (format == "h5" or format == "hdf5") and company == "terra15": # Terra15 HDF5

        pbar = tqdm(total=1, leave=True, desc="Reading Terra15 HDF5 file", disable=not show_progress)

        with h5.File(filepath,"r") as file_file:

            properties = dict(file_file.attrs)
            template = None
            dataset = file_file["data_product"]
            channels = np.arange(properties["nx"], dtype=int)
            channels, data_range = __channel_selection__(range_ch, channels)
            # loading the data conditioned

            # data loading
            # data = None
            # if load_data:
            #     data = __h5_biReader__(filepath, dataset["data"], data_range, copy_data=True)
            #     if data is None:
            #         data = __data__(dataset["data"], format, company, data_range)
            data = __data__(dataset["data"], format, company, data_range) if load_data else None
            fiber = "standard"
            dt = float(properties["dt_computer"])
            sampling_rate = 1 / dt
            o_sampling_rate = sampling_rate
            n_samples = int(properties["nt"])
            start_time = UTC(properties["file_start_gps_time"]) if properties["file_start_gps_time"] else UTC(properties["file_start_computer_time"])
            end_time = UTC(start_time + n_samples * dt)
            spatial_interval = float(properties["dx"])
            time_length = end_time - start_time
            gauge_length = float(properties["gauge_length"])
            channel_offset = int(properties["sensing_range_start"] / spatial_interval)
            units = 'strain-rate' if properties['data_product'] == 'strainrate' else properties['data_product']
            units = "m/s" if "velocity" in units else units

            conv_factor = None # conversion factor if given explicitly

    elif (format == "h5" or format == "hdf5") and company == "asn": # ASN OptoDAS HDF5 (It can be a bit more complex, so I"m trying to make it simple!)

        pbar = tqdm(total=1, leave=True, desc="Reading ASN HDF5 file", disable=not show_progress)

        with h5.File(filepath,"r") as file_file:

            template = None
            properties = h5_to_dict(file_file["acqSpec"])
            dataset = file_file["data"]
            n_channels = int(np.asarray(file_file["header"]["dimensionRanges"]["dimension1"]["size"][()]).squeeze())
            channels = np.arange(n_channels, dtype=int)
            channels, data_range = __channel_selection__(range_ch, channels)
            # loading the data conditioned

            # data loading
            # data = None
            # if load_data:
            #     data = __h5_biReader__(filepath, dataset, data_range, copy_data=True)
            #     if data is None:
            #         data = __data__(dataset, format, company, data_range)
            data = __data__(dataset, format, company, data_range) if load_data else None
            fiber = "standard"
            dt = float(file_file["header"]["dt"][()])
            sampling_rate = 1 / dt
            o_sampling_rate = sampling_rate
            n_samples = int(file_file["header"]["dimensionRanges"]["dimension0"]["size"][()].squeeze())
            start_time = UTC(float(file_file["header"]["time"][()]))
            end_time = UTC(start_time + n_samples * dt)
            original_channels = file_file["header"]["channels"]
            spatial_interval = float(file_file["header"]["dx"][()]) * (int(original_channels[1]) - int(original_channels[0]))
            time_length = end_time - start_time
            gauge_length = float(file_file["header"]["gaugeLength"][()])
            channel_offset = int(original_channels[0])
            units_value = file_file["header"]["sensitivityUnits"][()].squeeze().item()
            units = units_value.decode("utf-8") if isinstance(units_value, bytes) else str(units_value)
            conv_factor = float(file_file["header"]["sensitivities"][()].squeeze())
            # units = str(file_file["header"]["sensitivityUnits"][()])[3:-2]
            # conv_factor = file_file["header"]["sensitivities"][0,0]

    elif (format == "h5" or format == "hdf5") and company == "optasense": # OptaSense HDF5

        pbar = tqdm(total=1, leave=True, desc="Reading OptaSense HDF5 file", disable=not show_progress)

        with h5.File(filepath,"r") as file_file:

            properties = dict(file_file["Acquisition"].attrs)
            # print(properties)
            template = None
            dataset = file_file["Acquisition"]["Raw[0]"]
            channels = np.arange(int(file_file["Acquisition"]["Raw[0]"].attrs["NumberOfLoci"]), dtype=int)
            channels, data_range = __channel_selection__(range_ch, channels)
            # loading the data conditioned

            # data loading
            # data = None
            # if load_data:
            #     data = __h5_biReader__(filepath, dataset["RawData"], data_range, copy_data=True)
            #     if data is None:
            #         data = __data__(dataset["RawData"], format, company, data_range)
            data = __data__(dataset["RawData"], format, company, data_range) if load_data else None
            fiber = "standard"
            sampling_rate = float(dataset.attrs["OutputDataRate"])
            o_sampling_rate = sampling_rate
            dt = 1 / sampling_rate
            n_samples = int(file_file["Acquisition"]["Raw[0]"]["RawDataTime"].attrs["Count"])
            start_time_value = file_file["Acquisition"]["Raw[0]"]["RawDataTime"].attrs["PartStartTime"]
            start_time = UTC(start_time_value.decode("utf-8") if isinstance(start_time_value, bytes) else str(start_time_value))
            end_time = UTC(start_time + (n_samples - 1) * dt)
            spatial_interval = float(properties["SpatialSamplingInterval"])
            time_length = end_time - start_time
            gauge_length = float(properties["GaugeLength"])
            channel_offset = int(properties["StartLocusIndex"])
            units_value = dataset.attrs["RawDataUnit"]
            units = units_value.decode("utf-8") if isinstance(units_value, bytes) else str(units_value)
            conv_factor = None # conversion factor if given explicitly

    elif (format == "h5" or format == "hdf5") and company == "aragon": # Aragon Photonics HDAS HDF5

        pbar = tqdm(total=1, leave=True, desc="Reading Aragon Photonics HDF5 file", disable=not show_progress)

        with h5.File(filepath,"r") as file_file:

            template = None
            properties = dict(file_file.attrs)
            dataset = file_file["strain"]
            channels = np.arange(file_file["position"].size, dtype=int)
            channels, data_range = __channel_selection__(range_ch, channels)
            # loading the data conditioned
            # data loading
            # data = None
            # if load_data:
            #     data = __h5_biReader__(filepath, dataset, data_range, copy_data=True)
            #     if data is None:
            #         data = __data__(dataset, format, company, data_range)
            #     else:
            #         data *= 1e-9
            data = __data__(dataset, format, company, data_range) if load_data else None
            pbar.set_description("Extracting Attributes")
            fiber = "standard"
            sampling_rate = float(properties["trigger_frequency"][0])
            o_sampling_rate = sampling_rate
            dt = 1 / sampling_rate
            n_samples = int(file_file["time"].size)
            start_time = UTC(properties["Global_FileSaveIO_TimeStamp_s"][0])
            end_time = UTC(start_time + n_samples * dt)
            spatial_interval = float(properties["spatial_sampling"][0])
            time_length = end_time - start_time
            gauge_length = float(properties["Global_RAM_User_SET_Pulse_Width_(meter)"][0])
            channel_offset = properties["Global_TimeProcessing_Strain_Fiber Processed_Start_Point_(Integer)"][0]*-1 # ~90m inside interrogator
            channel_offset += (file_file["position"][0]/spatial_interval)
            units = list(file_file.keys())[2]
            conv_factor = None # conversion factor if given explicitly

    elif (format == "h5" or format == "hdf5") and company == "sintela": # Sintela Onyx HDF5
        print("Data units (strain, strain-rate...) can not be extracted from Sintela files\n"
             "you can set it manually by editing Record.units")
        pbar = tqdm(total=1, leave=True, desc="Reading Sintela HDF5 file", disable=not show_progress)

        with h5.File(filepath, "r") as file_file:

            template = None
            properties = dict(file_file["Acquisition"].attrs)
            dataset = file_file["/Acquisition/Raw[0]/RawData"]
            channels = np.arange(properties["NumberOfLoci"], dtype=int)
            channels, data_range = __channel_selection__(range_ch, channels)

            # data loading
            # data = None
            # if load_data:
            #     data = __h5_biReader__(filepath, dataset, data_range, copy_data=True)
            #     if data is None:
            #         data = __data__(dataset, format, company, data_range)
            data = __data__(dataset, format, company, data_range) if load_data else None
            fiber = properties["FiberID"]
            sampling_rate = properties["PulseRate"]
            o_sampling_rate = sampling_rate
            n_samples = dataset.shape[0]
            start_time = UTC(properties["MeasurementStartTime"].decode("utf-8")) if isinstance(properties["MeasurementStartTime"],bytes) else UTC(properties["MeasurementStartTime"])
            dt = 1 / sampling_rate
            end_time = UTC(start_time + n_samples * dt)
            time_length = end_time - start_time
            spatial_interval = float(properties["SpatialSamplingInterval"])
            channel_offset = properties["StartLocusIndex"]
            gauge_length = float(properties["GaugeLength"])
            units = "units" # unit is not coded in metadata for Sintela .h5
            conv_factor = None

    elif (format == "h5" or format == "hdf5") and company == "sensiphi": # SensiPhi HDF5

        pbar = tqdm(total=1, leave=True, desc="Reading SensiPhi HDF5 file", disable=not show_progress)

        with h5.File(filepath, "r") as file_file:

            template = None
            properties = dict(file_file["/"].attrs)
            sub_properties = json.loads(properties["Settings"][0])
            dataset = file_file.get("/RawData") if file_file.get("/ProcessedData") is None else file_file.get("/ProcessedData")
            raw = 1 if file_file.get("/ProcessedData") is None else 0   # flag for knowing when it is RawData or not
            dims = dataset.shape
            channels = np.arange(dataset.shape[-1], dtype=int) if raw == 1 else np.arange(dataset.shape[0], dtype=int)
            channels, data_range = __channel_selection__(range_ch, channels)

            # data loading
            # data = None
            # if load_data:
            #     data = __h5_biReader__(filepath, dataset, data_range, copy_data=True)
            #     if data is None:
            #         data = __data__(dataset, format, company, data_range)
            data = __data__(dataset, format, company, data_range) if load_data else None
            fiber = "standard"
            sampling_rate = 1 / (1e-6*float(properties["Record Period Microseconds"][0])/float(properties["Averaging Count"][0]))
            o_sampling_rate = sampling_rate
            n_samples = dims[0] if raw == 1 else dims[-1]
            start_time = UTC(properties["Start Time UTC"][0]) # UTC("2000-01-01T00:00:00")
            dt = 1 / sampling_rate
            end_time = UTC(start_time + (n_samples-1) * dt)
            time_length = end_time - start_time
            spatial_interval = float(sub_properties["DaqSettings"]["SkipSamples"])*0.1
            channel_offset = int(100/spatial_interval)
            gauge_length = float(sub_properties["DspSettings"]["SpatialResolutionMeters"]) # 1 # standard for xDAS. float(properties["GaugeLength"])
            units = properties.get("Units", "radians")[0]
            conv_factor = None

    elif format == "csv" and company == "apsensing": # AP Sensing DTS CSV file

        pbar = tqdm(total=1, leave=True, desc="Reading AP Sensing DTS CSV file", disable=not show_progress)
        template = None
        dataset = None
        properties, distances, timestamps, data = __dts_csv_reader__(filepath, load_data)
        channels, data_range = __channel_selection__(range_ch, np.arange(distances.size))
        fiber = "standard"
        dt = float(np.median(np.diff(timestamps)))
        sampling_rate = 1 / dt
        o_sampling_rate = sampling_rate
        # handle gaps and irregular sampling, fill gaps with NaN
        time_diff = np.diff(timestamps)
        sample_steps = np.maximum(1, np.rint(time_diff / dt))
        cumulative_steps = np.cumsum(sample_steps)
        sample_idx = np.concatenate(([0], cumulative_steps)).astype(int)
        n_samples = int(sample_idx[-1]) + 1

        if load_data:
            traces, data = data, np.full((n_samples, len(channels)), np.nan)
            data[sample_idx] = traces if data_range is None else traces[:, data_range]

        properties["sample_index"] = sample_idx
        start_time = UTC(timestamps[0])
        end_time = UTC(start_time+(n_samples - 1)*dt)
        time_length = end_time - start_time
        spatial_interval = round(float(distances[1]-distances[0]), 4)
        channel_offset = int(round(float(distances[0]) / spatial_interval))
        gauge_length = spatial_interval
        units = "temperature"
        conv_factor = None

	# ####################################################
	# CAUTION!! NON OFFICIAL / EXPERIMENTAL FORMATS, ONLY FOR SPECIAL CASES.
	# ####################################################

    elif format == "npy" and company == "bam": # .npy format for BAM. This might fail always since the unit is NON-COMMERCIAL!

        print("File format is a Numpy Class. It contains only the data, and so the metadata must be filled automatically in the code.")
        file_file = None
        properties = {}
        channels = None
        dataset = np.load(filepath)
        channels = np.arange(dataset.shape[1], dtype=int)
        channels, data_range = __channel_selection__(range_ch, channels)
        # loading the data conditioned
        data = __data__(filepath, format, company, data_range) if load_data else None
        fiber = "La Chida"
        sampling_rate = 100000
        o_sampling_rate = sampling_rate
        dt = 1/sampling_rate
        start_time = UTC("2023-03-01T00:00:00")
        spatial_interval = 0.4
        n_samples = int(dataset.shape[0])
        end_time = UTC(start_time + n_samples*dt)
        time_length = end_time - start_time
        gauge_length = 2
        channel_offset = None
        units = None
        conv_factor = None # conversion factor if given explicitly

    elif format == "npz" and company == "bam": # .npz format for BAM. This might fail always since the unit is NON-COMMERCIAL!

        print("File format is a Numpy Zip Class. No Gauge Length specified. Do not attempt to convert to Strain-Rate.")
        file_file = None
        properties = {}
        channels = None
        dataset = np.load(filepath)
        channels = np.arange(len(dataset["distance"]), dtype=int)
        channels, data_range = __channel_selection__(range_ch, channels)
        # loading the data conditioned
        data = __data__(filepath, format, company, data_range) if load_data else None
        fiber = "La Chida"
        sampling_rate = dataset["freq"]
        o_sampling_rate = sampling_rate
        dt = 1/sampling_rate
        start_time = UTC("2023-03-01T00:00:00")
        spatial_interval = dataset["distance"][1] - dataset["distance"][0]
        n_samples = int(dataset["time"][:-2].shape[0])
        end_time = UTC(start_time + n_samples*dt)
        time_length = end_time - start_time
        gauge_length = 2
        channel_offset = None
        units = None
        conv_factor = None # conversion factor if given explicitly

    elif (format == "h5" or format == "hdf5") and (company == "michele"): # .h5 format for Michele INGV"s decimated files from Silixa.

        pbar = tqdm(total=1, leave=True, desc="Reading Michele INGV decimated HDF5 file", disable=not show_progress)

        with h5.File(filepath, "r") as file_file:

            properties = dict(file_file.attrs)
            template = None
            dataset = file_file["Fiber"]
            channels = np.asarray(file_file["ChannelMap"])
            channels, data_range = __channel_selection__(range_ch, channels)
            # loading the data conditioned

            # data loading
            # data = None
            # if load_data:
            #     data = __h5_biReader__(filepath, dataset, data_range, copy_data=True)
            #     if data is None:
            #         data = __data__(dataset, format, company, data_range)
            data = __data__(dataset, format, company, data_range) if load_data else None
            fiber = properties.get("Fibre Type", b"").decode("UTF-8") or "standard"
            dt = float(properties["Sampletime"][0])
            sampling_rate = 1 / dt
            o_sampling_rate = properties["SamplingFrequency[Hz]"][0]
            n_samples = int(dataset.shape[0])
            start_time = UTC(properties["StartTime_txt"].decode("UTF-8")) if properties["StartTime_txt"] else UTC(properties["CPUTimeStamp_txt"].decode("UTF-8"))
            end_time = UTC(start_time + (n_samples-1) * dt)
            spatial_interval = float(properties["SpatialResolution[m]"][0])
            time_length = end_time - start_time
            gauge_length = float(properties["GaugeLength"][0])
            channel_offset = int(properties["OffsetLength"][0])
            units = "counts"
            conv_factor = None # conversion factor if given explicitly

    else:
        raise ValueError(f"{format} is not a recognized file format!")
    del dataset

    # Attributes for the Record class.
    attr_keys = [
        "basefile",
        "format",
        "company",
        "fiber",
        "properties",
        "channels",
        "n_channels",
        "sampling_rate",
        "o_sampling_rate",
        "dt",
        "start_time",
        "end_time",
        "spatial_interval",
        "n_samples",
        "time_length",
        "gauge_length",
        "channel_offset",
        "data",
        "units",
        "conv_factor",
        "file_size"
        ]

    # convert the type of the data to floating, ready for processing
    # if not np.issubdtype(data.dtype, np.floating) and load_data is True:
    #     data = data.astype(float, copy=False)

    attributes = [template if template is not None else filepath,
                format,
                company,
                fiber,
                h5_to_dict(properties),
                np.array(channels),
                len(channels),
                sampling_rate,
                o_sampling_rate,
                dt,
                start_time,
                end_time,
                spatial_interval,
                n_samples,
                time_length,
                round(gauge_length,4),
                channel_offset,
                data,
                units,
                conv_factor,
                file_size
                ]

    attributes = dict(zip(attr_keys,attributes))
    pbar.update(1)
    pbar.set_description("Read File ✓")
    # pbar.close()
    return attributes



"""Core reading functions"""

def h5_to_dict(h5_obj):
    """Recursive method to convert all h5py Objects into dictionaries."""
    result = {key: h5_to_dict(item) if isinstance(item, h5.Group) else item[()] if isinstance(item, h5.Dataset) else item for key, item in h5_obj.items()}
    return result


def __channel_selection__(range_ch, channels_all):
    """Checks the channels and the selected channels for the data."""
    channels_all = np.asarray(channels_all, dtype=int)

    if range_ch is None:
        return channels_all, None

    if isinstance(range_ch, (int, np.integer)):
        selector = [int(range_ch)]

    elif isinstance(range_ch, tuple):
        ch0, chf = sorted(range_ch)
        selector = slice(ch0, chf + 1)

    elif isinstance(range_ch, (list, np.ndarray)):
        selector = np.asarray(range_ch, dtype=int)

    else:
        raise TypeError("range_ch must be None, int, tuple, list, or np.ndarray")

    return channels_all[selector], selector


def __data__(extract_point, format, company, range_ch, LAG=None):
    """Extracts the data depending on the file type"""

    # it would be nice if manufacturer would save their data as (distance, time) shape initially.
    # it would allow for fast processing.
    if format in ("h5", "hdf5"):

        if company in ("silixa", "asn", "optasense", "aragon", "sintela", "terra15", "sensiphi", "michele"):
            dims = extract_point.shape
            if company == "sensiphi":
                extract_point = extract_point[:,0,:] if dims[1] == 1 else extract_point[:,:,:] # if dims != 1, then is OTDR three optical channels
                # ERASE!
                return extract_point
            if range_ch is None:
                values = extract_point[:,:]
            else:
                values = extract_point[:, range_ch]
            if company == "aragon":
                values *= 1e-9  # Convert from nanostrain to strain
            # return np.ascontiguousarray(values.T)
            return values

        elif company == "febus":
            dims = extract_point.shape
            values = extract_point[:, :LAG, :].reshape(dims[0] * LAG, dims[2])
            if range_ch is not None:
                values = values[:, range_ch]
            # return np.ascontiguousarray(values.T)
            return values

    elif format == "tdms" and company == "silixa":

        values = extract_point.as_dataframe().to_numpy()
        if range_ch is not None:
            values = values[:, range_ch]
        # return np.ascontiguousarray(values.T)
        return values

    # ####################################################
    # CAUTION!! NON OFFICIAL / EXPERIMENTAL FORMATS, ONLY FOR SPECIAL CASES.
    # ####################################################

    elif format == "npy" and company == "bam":
        values = np.load(extract_point)
        if range_ch is not None:
            values = values[:, range_ch]
        # return np.ascontiguousarray(values.T)
        return values

    elif format == "npz" and company == "bam":
        values = np.load(extract_point)["ph"]
        if range_ch is not None:
            values = values[:, range_ch]
        # return np.ascontiguousarray(values.T)
        return values


def __dts_csv_reader__(filepath, load_data=True):
    """Reads the AP Sensing DTS CSV export: ``;``-separated columns, ``,``-separated decimals.
    First four rows (``Date:``, ``Time:``, ``X Units:``, ``Y Units:``) hold one entry
    per trace, the following rows the distance and one value per trace.

    Returns
    -------
    properties : dict
        Header information to fill metadata.
    distances : np.ndarray
        Distance of each channel [m].
    timestamps : np.ndarray
        Unix time of each trace, (as written in the file, check time zone!).
    data : np.ndarray | None
        Data of shape ``(n_samples, n_channels)``.
    """

    import pandas as pd
    from datetime import datetime, timezone

    if isinstance(filepath, str):
        filepath = open(filepath, "rb")
    with filepath as file:
        header = [file.readline().decode("latin-1").strip().split(";")[1:] for _ in range(4)]
        table = pd.read_csv(file, sep=";", decimal=",", header=None, usecols=None if load_data else [0])
    times = [f"{d} {t}" for d, t in zip(header[0], header[1])]
    timestamps = np.array([datetime.strptime(t, "%d/%m/%Y %H:%M:%S").replace(tzinfo=timezone.utc).timestamp() for t in times])
    properties = {"x_units": header[2][0].strip("[]"), "y_units": header[3][0].strip("[]"), "trace_times": np.array(times)}
    distances = table[0].to_numpy()
    data = table.iloc[:, 1:].to_numpy().T if load_data else None
    return properties, distances, timestamps, data


def s3_file(filepath, company, range_ch=None, format=None, load_data=True, show_progress=True, storage_opts=None):
    """Reads a fibre optic sensing file stored in a S3-compatible filesystem.

    Parameters
    ----------
    filepath : str
        Complete S3 URI of the file
    company : str
        Manufacturer of the fibre optic sensing unit that produced the data
        (check :func:`~fobench.core.tools.file_io.read_data`)
    range_ch : int or list, optional
        Channels range to load
    format : str, optional
        Format of the file to read (suffix)
    load_data : bool, optional
        Load the data when variable is ``True``. else it's only the metadata
    show_progress : bool, optional
        Shows the file-reading progress bar
    storage_opts : dict, optional
        Options to be passed to the S3 filesystem. Needed as credentials and temporal file handling.

    Returns
    -------
    dict
        Record data and metadata attributes

    """


    import s3fs
    s3 = s3fs.S3FileSystem(**(storage_opts or {}))

    with s3.open(filepath,"rb") as remote_file:

        attributes = read_data(filepath=remote_file, company=company, range_ch=range_ch,
                                format=format, load_data=load_data, show_progress=show_progress)
    attributes["basefile"] = filepath

    return attributes


def __tdms_biReader__(filepath, tdms_metadata, range_ch, copy_data=True):
    """Fast simple reader of TDMS as binary, superior to nptdms package,
    but only works for a certain specific layout. Lets hope that tdms stays like that.
    DAMN I HATE TDMS, so unceessary, so inconvenient.

    Parameters
    ----------
    filepath : str
        Global or partial path where the data is located.
    tdms_metadata : _type_
        _description_
    range_ch : array or list
        Range of channels to slice the data
    copy_data : bool, optional
        Load the data into memory.

    Returns
    -------
    np.array()
        Full data matrix of the sensing

    """

    segments = tdms_metadata._reader._segments
    segment = segments[0]

    content = tdms_metadata["Measurement"]
    channels = content.channels()
    n_channels, n_samples, dtype = len(channels), len(channels[0]), np.dtype(channels[0].dtype)
    n_bytes = segment.next_segment_pos -segment.data_position

    values = np.memmap(filepath, mode="r", dtype=dtype, offset=segment.data_position, shape=(n_samples, n_channels), order="C")

    if range_ch is not None:
        values = values[:,range_ch]
    if copy_data:
        # values = np.array(values.T, copy=True, order="C")
        values = np.array(values, copy=True)

    return values


def __h5_biReader__(filepath, dataset, range_ch=None, copy_data=True):
    """Fast simple reader of H5 as binary, superior to h5py package,
    but only works for a certain specific layout.

    Parameters
    ----------
    filepath : str
        Global or partial path where the data is located.
    tdms_metadata : _type_
        _description_
    range_ch : array or list
        Range of channels to slice the data
    copy_data : bool, optional
        Load the data into memory.

    Returns
    -------
    np.array()
        Full data matrix of the sensing

    """

    # if the dataset has the following complications, then the fast reader would not work, and so we must fall back to the old reader.
    # still the old one is fast, but this one is muuuuch faster :)
    if not isinstance(dataset, h5.Dataset):
        return None

    if not isinstance(filepath, str):
        return None

    if dataset.chunks is not None:
        return None

    if dataset.compression is not None:
        return None

    if dataset.shuffle or dataset.fletcher32:
        return None

    offset = dataset.id.get_offset()

    if offset is None:
        return None

    values = np.memmap(filepath, mode="r", dtype=dataset.dtype, offset=offset, shape=dataset.shape, order="C")

    if range_ch is not None:
        values = values[:, range_ch]

    if copy_data:
        values = np.array(values, copy=True)

    return values


"""Methods for writing in original format"""

def write_data(Record, filepath=None, company=None, format=None, template=None):
    """Manages saving of data in the original format as it was written from the manufacturer.
    Check format and company available (format, company) from :func:`~fobench.core.tools.file_io.read_data`.
    "We can possibly try to give options to save in another format but it will
    require knowing previously the formats somehow"

    Parameters
    ----------
    Record : :class:`~fobench.core.record.Record`
        Record class instance.
    filepath : str, optional
        Complete path including name to be saved and the format after the dot.
        "path/where/to/save/file.h5".
    company : str, optional
        Manufacturer or the instrument that generates the data.
    template : pickle
        Dictionary template object from where to dump the data.

    Raises
    ------
    ValueError
        Filepath is required.

    """

    if filepath is None:
        raise ValueError("filepath is required")

    # format = filepath.split(".")[-1] # accessing the desired format from the string of the file path.

    source_template = Record.__basefile__ if template is None else template

    if format == "tdms" and company == "silixa": # Silixa TDMS

        pbar = tqdm(total=1, leave=True, desc="Saving in Silixa TDMS file")
        template = __clone_template__(source_template)
        root_properties = dict(template["root_properties"])

        # Resolve TDMS group/channels from template structure
        groups = template.get("groups", template.get("group_properties", {}))
        gname = template.get("group_name", "Measurement")
        if gname not in groups and len(groups) > 0:
            gname = next(iter(groups))
        group_info = groups[gname]
        group_properties = dict(group_info.get("properties", {}))
        channels_template = group_info.get("channels", template.get("channels", []))

        # map Record attrs back to TDMS root properties
        root_properties["SamplingFrequency[Hz]"] = float(Record.sampling_rate)
        root_properties["ISO8601 Timestamp"] = Record.start_time.isoformat()
        root_properties["SpatialResolution[m]"] = float(Record.spatial_interval)
        root_properties["GaugeLength"] = float(Record.gauge_length)
        root_properties["OffsetLength"] = float(Record.channel_offset)

        # keep only current channels (supports crop)
        ch_map = {str(ch["name"]): ch for ch in channels_template}
        selected = [ch_map[str(c)] for c in Record.channels]

        objects = [tdms.RootObject(properties=root_properties), tdms.GroupObject(gname, properties=group_properties)]

        for i, ch in enumerate(selected):
            objects.append(
                tdms.ChannelObject(
                    gname,
                    str(ch["name"]),
                    np.asarray(Record.data[:, i]),
                    # np.rint(np.clip(Record.data[:, i], np.iinfo(np.int16).min, np.iinfo(np.int16).max)).astype(np.int16), # scales back to int16, buuuut with precision errors if data gets distorted by processing.
                    properties=dict(ch.get("properties", {})),
                )
            )

        with tdms.TdmsWriter(filepath, mode="w") as w:
            w.write_segment(objects)

    elif (format == 'h5' or format == 'hdf5') and company == 'sintela': # Sintela H5 files.

        pbar = tqdm(total=1, leave=True, desc="Saving in Sintela HDF5 file")
        dataset_path = "/Acquisition/Raw[0]/RawData"
        acquisition_path = "/Acquisition"
        raw_group_path = "/Acquisition/Raw[0]"
        template = __clone_template__(source_template)

        dataset_node = __find_h5_node_by_path__(template, dataset_path)
        acquisition_node = __find_h5_node_by_path__(template, acquisition_path)
        raw_group_node = __find_h5_node_by_path__(template, raw_group_path)

        # Preserve original type as much as possible for compatibility.
        target_dtype = np.dtype(dataset_node["dtype"])
        output_data = np.asarray(Record.data)
        if np.issubdtype(target_dtype, np.integer):
            info = np.iinfo(target_dtype)
            output_data = np.rint(np.clip(output_data, info.min, info.max)).astype(target_dtype)
        else:
            output_data = output_data.astype(target_dtype, copy=False)

        dataset_node["data"] = output_data
        dataset_node["shape"] = output_data.shape

        # Keep chunking only if dimensions still fit new shape.
        chunks = dataset_node.get("chunks")
        if chunks is not None:
            if len(chunks) != len(output_data.shape) or any(ch > sh for ch, sh in zip(chunks, output_data.shape)):
                dataset_node["chunks"] = None

        # Update Sintela metadata from Record state.
        acquisition_node.setdefault("attrs", {})
        acquisition_node["attrs"].update({
            "FiberID": Record.fiber,
            "PulseRate": Record.sampling_rate,
            "MeasurementStartTime": (Record.start_time.isoformat()).encode("utf-8"),
            "NumberOfLoci": int(Record.data.shape[1]),
            "SpatialSamplingInterval": Record.spatial_interval,
            "StartLocusIndex": int(round(Record.channel_offset / Record.spatial_interval)),
            "GaugeLength": Record.gauge_length
        })

        # If Raw[0] carries channel count, keep it coherent.
        raw_group_node.setdefault("attrs", {})
        if "NumberOfLoci" in raw_group_node["attrs"]:
            raw_group_node["attrs"]["NumberOfLoci"] = int(Record.data.shape[1])

        with h5.File(filepath, "w") as f:
            __h5_writer__(template, f)

    elif (format == 'h5' or format == 'hdf5') and company == 'aragon': # Aragon H5 files.

        pbar = tqdm(total=1, leave=True, desc='Saving in Aragon HDF5 file')
        template = __clone_template__(source_template)

        strain_path = "/strain"
        time_path = "/time"
        position_path = "/position"

        strain_node = __find_h5_node_by_path__(template, strain_path)
        time_node = __find_h5_node_by_path__(template, time_path)
        position_node = __find_h5_node_by_path__(template, position_path)

        # Aragon reader converts nanostrain -> strain (x1e-9), so invert on write.
        strain_out = np.asarray(Record.data) * 1e9
        strain_dtype = np.dtype(strain_node["dtype"])
        if np.issubdtype(strain_dtype, np.integer):
            info = np.iinfo(strain_dtype)
            strain_out = np.rint(np.clip(strain_out, info.min, info.max)).astype(strain_dtype)
        else:
            strain_out = strain_out.astype(strain_dtype, copy=False)
        strain_node["data"] = strain_out
        strain_node["shape"] = strain_out.shape

        # Keep chunking only if dimensions still fit new shape.
        chunks = strain_node.get("chunks")
        if chunks is not None:
            if len(chunks) != len(strain_out.shape) or any(ch > sh for ch, sh in zip(chunks, strain_out.shape)):
                strain_node["chunks"] = None

        # Rebuild time axis in file units (seconds from start).
        t_dtype = np.dtype(time_node["dtype"])
        t_vals = np.arange(Record.data.shape[0], dtype=np.float64) * (1.0 / Record.sampling_rate)
        t_vals = t_vals.astype(t_dtype, copy=False)
        time_node["data"] = t_vals
        time_node["shape"] = t_vals.shape

        # Rebuild position axis in meters from current channel selection.
        if Record.channels is not None and len(Record.channels) == Record.data.shape[1]:
            p_vals = np.asarray(Record.channels, dtype=np.float64) * float(Record.spatial_interval)
        else:
            p_vals = np.arange(Record.data.shape[1], dtype=np.float64) * float(Record.spatial_interval)
        p_dtype = np.dtype(position_node["dtype"])
        p_vals = p_vals.astype(p_dtype, copy=False)
        position_node["data"] = p_vals
        position_node["shape"] = p_vals.shape

        # Update known Aragon root attrs while preserving original dtype/shape style.
        root_attrs = template.setdefault("attrs", {})
        __update_h5_attr_like__(root_attrs, "trigger_frequency", float(Record.sampling_rate))
        __update_h5_attr_like__(root_attrs, "spatial_sampling", float(Record.spatial_interval))
        __update_h5_attr_like__(root_attrs, "Global_RAM_User_SET_Pulse_Width_(meter)", float(Record.gauge_length))
        __update_h5_attr_like__(root_attrs, "fiber_position_offset", float(Record.channel_offset) * float(Record.spatial_interval))
        __update_h5_attr_like__(root_attrs, "Global_FileSaveIO_TimeStamp_s", float(Record.start_time))

        with h5.File(filepath, "w") as f:
            __h5_writer__(template, f)

    elif (format == 'h5' or format == 'hdf5') and company == 'asn': # ASN H5 files.

        pbar = tqdm(total=1, leave=True, desc='Saving in ASN HDF5 file')
        template = __clone_template__(source_template)

        # Core data and mandatory header paths.
        data_node = __find_h5_node_by_path__(template, "/data")
        dt_node = __find_h5_node_by_path__(template, "/header/dt")
        t0_node = __find_h5_node_by_path__(template, "/header/time")
        n0_node = __find_h5_node_by_path__(template, "/header/dimensionRanges/dimension0/size")
        n1_node = __find_h5_node_by_path__(template, "/header/dimensionRanges/dimension1/size")
        ch_node = __find_h5_node_by_path__(template, "/header/channels")
        dx_node = __find_h5_node_by_path__(template, "/header/dx")
        gl_node = __find_h5_node_by_path__(template, "/header/gaugeLength")

        # Preserve on-disk dtype as much as possible for compatibility/size.
        out = np.asarray(Record.data)
        out_dtype = np.dtype(data_node["dtype"])
        if np.issubdtype(out_dtype, np.integer):
            info = np.iinfo(out_dtype)
            out = np.rint(np.clip(out, info.min, info.max)).astype(out_dtype)
        else:
            out = out.astype(out_dtype, copy=False)
        data_node["data"] = out
        data_node["shape"] = out.shape
        chunks = data_node.get("chunks")
        if chunks is not None:
            if len(chunks) != len(out.shape) or any(ch > sh for ch, sh in zip(chunks, out.shape)):
                data_node["chunks"] = None

        # Scalar datasets in header.
        dt_val = np.array(1.0 / float(Record.sampling_rate), dtype=np.dtype(dt_node["dtype"]))
        dt_node["data"] = dt_val
        dt_node["shape"] = dt_val.shape

        t0_val = np.array(float(Record.start_time), dtype=np.dtype(t0_node["dtype"]))
        t0_node["data"] = t0_val
        t0_node["shape"] = t0_val.shape

        n0_val = np.array(int(Record.data.shape[0]), dtype=np.dtype(n0_node["dtype"]))
        n1_val = np.array(int(Record.data.shape[1]), dtype=np.dtype(n1_node["dtype"]))
        n0_node["data"], n0_node["shape"] = n0_val, n0_val.shape
        n1_node["data"], n1_node["shape"] = n1_val, n1_val.shape

        # Channels and spacing.
        if Record.channels is not None and len(Record.channels) == Record.data.shape[1]:
            channels = np.asarray(Record.channels, dtype=np.float64)
        else:
            channels = np.arange(Record.data.shape[1], dtype=np.float64) + float(Record.channel_offset)
        ch_dtype = np.dtype(ch_node["dtype"])
        if np.issubdtype(ch_dtype, np.integer):
            info = np.iinfo(ch_dtype)
            channels = np.rint(np.clip(channels, info.min, info.max)).astype(ch_dtype)
        else:
            channels = channels.astype(ch_dtype, copy=False)
        ch_node["data"] = channels
        ch_node["shape"] = channels.shape

        chan_step = 1.0
        if channels.size > 1:
            step = float(channels[1]) - float(channels[0])
            if step != 0:
                chan_step = step
        dx_val = np.array(float(Record.spatial_interval) / chan_step, dtype=np.dtype(dx_node["dtype"]))
        dx_node["data"] = dx_val
        dx_node["shape"] = dx_val.shape

        gl_val = np.array(float(Record.gauge_length), dtype=np.dtype(gl_node["dtype"]))
        gl_node["data"] = gl_val
        gl_node["shape"] = gl_val.shape

        # Optional unit update if present in file structure.
        try:
            u_node = __find_h5_node_by_path__(template, "/header/sensitivityUnits")
            u_dtype = np.dtype(u_node["dtype"])
            if u_dtype.kind in ("S", "a"):
                u_val = np.array(str(Record.units).encode("utf-8"), dtype=u_dtype)
            elif u_dtype.kind == "U":
                u_val = np.array(str(Record.units), dtype=u_dtype)
            else:
                u_val = np.array(str(Record.units))
            u_node["data"] = u_val
            u_node["shape"] = u_val.shape
        except KeyError:
            pass

        with h5.File(filepath, "w") as f:
            __h5_writer__(template, f)

    elif format in ("h5", "hdf5") and company == "michele":

        pbar = tqdm(total=1, leave=True, desc="Saving Michele INGV HDF5 file")
        template = __clone_template__(source_template)

        data_node = __find_h5_node_by_path__(template, "/Fiber")
        channel_node = __find_h5_node_by_path__(template, "/ChannelMap")

        # Preserve the original data type.
        output_data = np.asarray(Record.data)
        target_dtype = np.dtype(data_node["dtype"])

        if np.issubdtype(target_dtype, np.integer):
            info = np.iinfo(target_dtype)
            output_data = np.rint(np.clip(output_data, info.min, info.max)).astype(target_dtype)
        else:
            output_data = output_data.astype(target_dtype, copy=False)

        data_node["data"] = output_data
        data_node["shape"] = output_data.shape

        chunks = data_node.get("chunks")
        if chunks is not None:
            if len(chunks) != output_data.ndim or any(chunk > size for chunk, size in zip(chunks, output_data.shape)):
                data_node["chunks"] = None

        # Update the channel map.
        channels = np.asarray(Record.channels, dtype=np.dtype(channel_node["dtype"]))
        channel_node["data"] = channels
        channel_node["shape"] = channels.shape

        # Update the metadata affected by processing.
        root_attrs = template.setdefault("attrs", {})
        start_time = Record.start_time.isoformat() + "Z"

        updated_attrs = {
            "StartTime": int(round(float(Record.start_time) * 1e6)),
            "StartTime_txt": start_time.encode("UTF-8"),
            "Samplerate": float(Record.sampling_rate),
            "Sampletime": 1.0 / float(Record.sampling_rate),
            "SamplingFrequency[Hz]": float(Record.o_sampling_rate),
            "SpatialResolution[m]": float(Record.spatial_interval),
            "GaugeLength": float(Record.gauge_length),
            "OffsetLength": float(Record.channel_offset),
            "MeasureLength[m]": float(Record.data.shape[1] * Record.spatial_interval)
        }

        for key, value in updated_attrs.items():
            __update_h5_attr_like__(root_attrs, key, value)

        with h5.File(filepath, "w") as file:
            __h5_writer__(template, file)
            # recreate dimension links inside the new HDF5 file. Otherwise, h5py objects exist there.
            file["Fiber"].dims[0].attach_scale(file["t"])
            file["Fiber"].dims[1].attach_scale(file["x"])
            file["ChannelMap"].dims[0].attach_scale(file["cm"])

    else:
        raise ValueError(f"Writing format '{format}' for company '{company}' is not supported")

    pbar.update(1)
    pbar.set_description("File Saved ✓")


def write_as(Record, filepath=None, company=None):
    """Write Record data using another supported file structure.

    Parameters
    ----------
    Record : :class:`~fobench.core.record.Record`
        Record instance containing the data and metadata to write.
    filepath : str
        Destination filepath, including its extension.
    company : str
        Company format used to structure the destination file.

    """

    if filepath is None:
        raise ValueError("filepath is required")

    company = company.lower()
    format = filepath.rsplit(".", 1)[-1].lower()
    template_format = "h5" if format == "hdf5" else format
    template_name = f"{company}_{template_format}.pkl"
    core_path = os.path.dirname(os.path.dirname(__file__))
    template_path = os.path.join(core_path, "io_templates", template_name)

    if not os.path.isfile(template_path):

        raise ValueError(f"No writing template available for '{company}' and '{format}'")

    with open(template_path, "rb") as handler:

        template = pkl.load(handler)

    write_data(Record, filepath=filepath, company=company, format=template_format, template=template)


"""H5/HDF5 explorers, templates, internals and writers"""

def __h5_writer__(template, file):
    """Handles writing of H5/HDF5 files.

    Parameters
    ----------
    template : dict
        Lightweight template of the h5 structure file.
    file : h5 obj
        Opened H5 file to where to save the data.

    Raises
    ------
    ValueError
        _description_

    """

    node_type = template.get("type") or template.get("kind")  # support both keys if needed

    # Determine name in parent
    if template["path"] == "/":  # root
        current_obj = file
    else:
        name = template["path"].split("/")[-1]
        if node_type == "group":
            current_obj = file.create_group(name)
        elif node_type == "dataset":
            data = template.get("data")
            dtype_out, data = __coerce_h5_dtype_and_data__(template.get("dtype"), data)
            shape_out = template["shape"] if data is None else np.asarray(data).shape
            kwargs = {
                "dtype": dtype_out,
                "chunks": template.get("chunks"),
                "compression": template.get("compression"),
                "maxshape": template.get("maxshape"),
            }
            kwargs = {k: v for k, v in kwargs.items() if v is not None}

            # h5 scalar datasets (shape=() or with empty shapes) cannot be extendable/chunked/compressed.
            if shape_out == ():
                kwargs.pop("maxshape", None)
                kwargs.pop("chunks", None)
                kwargs.pop("compression", None)

            if data is None:
                current_obj = file.create_dataset(
                    name,
                    shape=shape_out,
                    **kwargs,
                )
            else:
                current_obj = file.create_dataset(
                    name,
                    data=data,
                    **kwargs,
                )
        else:
            raise ValueError(f"Unknown node type at {template['path']}")

    # Set attributes
    for k, v in template.get("attrs", {}).items():
        try:
            current_obj.attrs[k] = v
        except (TypeError, ValueError):
            # Some attrs like cross-file references are not transferable to a new file.
            continue

    # Recurse into children
    for child_name, child_node in template.get("children", {}).items():
        __h5_writer__(child_node, current_obj)


def __coerce_h5_dtype_and_data__(dtype_in, data):
    """Converts template dtype/data to a HDF5-compatible representation.

    Parameters
    ----------
    dtype_in : str or numpy.dtype or None
        dtype extracted from template metadata.
    data : object
        Dataset payload. Can be ``None`` for placeholder datasets.

    Returns
    -------
    tuple
        ``(dtype_out, data_out)``.

    """

    try:
        np_dtype = np.dtype(dtype_in) if dtype_in is not None else None
    except Exception:
        np_dtype = None

    # Most dtypes are already valid. Unicode/object need normalization below.
    if np_dtype is not None and np_dtype.kind not in ("O", "U", "S"):
        return np_dtype, data

    # Object dtypes are not directly writable by h5py. Map to safe alternatives.
    if data is None:
        return h5.string_dtype(encoding="utf-8"), None

    arr = np.asarray(data)
    if arr.dtype.kind in ("U", "S"):
        def _to_text(x):
            if isinstance(x, (bytes, np.bytes_)):
                return x.decode("utf-8", errors="replace")
            return str(x)
        if arr.shape == ():
            return h5.string_dtype(encoding="utf-8"), _to_text(arr.item())
        out = np.vectorize(_to_text, otypes=[object])(arr)
        return h5.string_dtype(encoding="utf-8"), out

    if arr.dtype.kind != "O":
        return arr.dtype, arr

    # Object payload: infer from first non-None value.
    sample = None
    for vv in arr.ravel():
        if vv is not None:
            sample = vv
            break

    if isinstance(sample, (str, bytes, np.str_, np.bytes_)) or sample is None:
        def _to_text(x):
            if x is None:
                return ""
            if isinstance(x, (bytes, np.bytes_)):
                return x.decode("utf-8", errors="replace")
            return str(x)
        if arr.shape == ():
            return h5.string_dtype(encoding="utf-8"), _to_text(arr.item())
        out = np.vectorize(_to_text, otypes=[object])(arr)
        return h5.string_dtype(encoding="utf-8"), out

    # Fallback: try numeric cast, else stringify.
    try:
        out = arr.astype(np.float64)
        return out.dtype, out
    except Exception:
        if arr.shape == ():
            return h5.string_dtype(encoding="utf-8"), "" if arr.item() is None else str(arr.item())
        out = np.vectorize(lambda x: "" if x is None else str(x), otypes=[object])(arr)
        return h5.string_dtype(encoding="utf-8"), out


def scan_template(filepath, company="", format="", storage_opts=None):
    """Opens a local or S3 file and scans its structure into a lightweight template dictionary.

    Parameters
    ----------
    filepath : str
        Path to the file. Paths starting with ``"s3://"`` are opened with :mod:`s3fs`.
    company : str, optional
        Manufacturer of the instrument that generated the data.
    format : str, optional
        Format of the file, either ``"tdms"``, ``"hdf5"`` or ``"h5"``.
    storage_opts : dict, optional
        Keyword arguments passed to :class:`~s3fs.core.S3FileSystem` for S3 paths.

    Returns
    -------
    dict
        Lightweight version of the architecture of the file, used to recreate the file
        when saving data in its original format.
    """

    if isinstance(filepath, str) and filepath.startswith("s3://"):
        import s3fs
        s3 = s3fs.S3FileSystem(**(storage_opts or {}))
        opener = s3.open(filepath, "rb")
    else:
        opener = open(filepath, "rb")

    with opener as raw_file:

        if format == "tdms":
            opened_file = tdms.TdmsFile.read(raw_file)

            return __scan_template__(opened_file, company=company, format=format)

        if format in ("hdf5","h5"):
            with h5.File(raw_file, "r") as opened_file:

                return __scan_template__(opened_file, company=company, format=format)


def __scan_template__(core_file, company="", format=""):
    """Scans the structure of the file and saves it as a lightweight version dictionary.

    Parameters
    ----------
    core_file : file object
        File object once it is opened.
    company : str,
        Manufacturer or the instrument that generates the data.
    format : str, optional
        Format of the file where the data is coming from.

    Returns
    -------
    dict
        Lightweight version of the architecture of the file.
        Used for later recreation of the file to save information in original format.

    """

    native_template = None

    if format == "tdms" and company == "silixa": # Silixa TDMS

        native_template = {
            "root_properties": dict(core_file.properties),  # unchanged
            "group_properties": {
                "Measurement": {
                    "properties": dict(core_file["Measurement"].properties),  # unchanged
                    "channels": [
                        {
                            "name": ch.name,
                            "properties": dict(ch.properties),  # unchanged
                            "dtype": ch.dtype,                  # for writer
                        }
                        for ch in core_file["Measurement"].channels()
                    ],
                }
            },
        }

    elif format in ('h5', 'hdf5'): # evaluate for HDF5 files. Company specification MIGHT not be needed.

        native_template = __scan_hdf5__(core_file)

    return native_template

def __scan_hdf5__(obj):
    """Scans a H5/HDF5 paths and structure to a lightweight version.
    Scan recurrence included for deeper layers.

    Parameters
    ----------
    obj : H5 object
        H5/HDF5 object, usually given after reading it.

    Returns
    -------
    dict
        Dictionary containing the structure of the scanned H5 file. No dataset.

    """

    node = {
        "path": obj.name,
        "type": "group" if isinstance(obj, h5.Group) else "dataset",
        "attrs": dict(obj.attrs)
    }

    if isinstance(obj, h5.Dataset):

        node.update({
            "shape": obj.shape,
            "dtype": obj.dtype.str,
            "chunks": obj.chunks,
            "compression": obj.compression,
            "maxshape": obj.maxshape,
        })

    else:

        node["children"] = {
            key: __scan_hdf5__(obj[key])
            for key in obj.keys()
        }

    return node


def __find_h5_node_by_path__(template, target_path):
    """Returns a node from a scanned HDF5 template tree by absolute path.

    Parameters
    ----------
    template : dict
        Root node of the lightweight HDF5 template created by __scan_hdf5__.
    target_path : str
        Absolute HDF5-style path to retrieve (for example: /Acquisition/Raw[0]/RawData).

    Returns
    -------
    dict
        Template node corresponding to ``target_path``.

    Raises
    ------
    KeyError
        If any path component is missing in the template tree.

    """
    if target_path == "/":
        return template

    parts = [p for p in target_path.strip("/").split("/") if p]
    node = template

    for part in parts:
        children = node.get("children", {})
        if part not in children:
            raise KeyError(f'HDF5 template path not found: "{target_path}" (missing "{part}")')
        node = children[part]

    return node


def __update_h5_attr_like__(attrs, key, value):
    """Update an HDF5 attribute while preserving the original storage style.

    Parameters
    ----------
    attrs : dict
        Attribute dictionary of a template node.
    key : str
        Attribute name to update.
    value : object
        New value for the attribute.

    """
    if key not in attrs:
        attrs[key] = value
        return

    current = attrs[key]
    if isinstance(current, np.ndarray):
        out = np.array(current, copy=True)
        if out.size == 0:
            attrs[key] = np.array([value], dtype=out.dtype)
        else:
            out.flat[0] = value
            attrs[key] = out
    elif isinstance(current, np.generic):
        attrs[key] = np.array(value, dtype=current.dtype)[()]
    else:
        attrs[key] = value


def __clone_template__(obj):
    """Clones a template object recursively with safe fallbacks for HDF5 objects.

    Parameters
    ----------
    obj : object
        Template object to clone.

    Returns
    -------
    object
        Cloned object. Non-copyable objects (for example some HDF5 references)
        are returned as-is.

    """

    if isinstance(obj, dict):
        return {k: __clone_template__(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [__clone_template__(v) for v in obj]
    if isinstance(obj, tuple):
        return tuple(__clone_template__(v) for v in obj)
    if isinstance(obj, np.ndarray):
        return np.array(obj, copy=True)
    if isinstance(obj, (str, bytes, int, float, bool, type(None), np.generic)):
        return obj

    try:
        return copy.deepcopy(obj)
    except Exception:
        # Keep object as-is if it cannot be deep-copied (happens often with h5py references). These H5 are waaay more complex and more diverse than what I thought.
        return obj