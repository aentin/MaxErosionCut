# -*- coding: utf-8 -*-

import arcpy
import heapq
import numpy as np

class Toolbox(object):
    def __init__(self):
        """Define the toolbox (the name of the toolbox is the name of the
        .pyt file)."""
        self.label = "MaxErosionCut"
        self.alias = "Расчёт максимального эрозионного вреза"

        # List of tool classes associated with this toolbox
        self.tools = [MaxErosionCut]


class MaxErosionCut(object):
    def __init__(self):
        """Define the tool (tool name is the name of the class)."""
        self.label = "Calculate max erosion cut"
        self.description = ""
        self.canRunInBackground = False

    def getParameterInfo(self):
        """Define parameter definitions"""
        
        # Input DEM
        param0 = arcpy.Parameter(
            displayName="Input DEM",
            name="in_DEM",
            datatype=["DERasterDataset", "GPRasterLayer"],
            parameterType="Required",
            direction="Input")
        
        # Output raster dataset
        param1 = arcpy.Parameter(
            displayName="Output max erosion cut raster",
            name="out_MaxErosionCut",
            datatype=["DERasterDataset", "GPRasterLayer"],
            parameterType="Required",
            direction="Output")

        params = [param0, param1]
        return params

    def isLicensed(self):
        """Set whether tool is licensed to execute."""
        return True

    def updateParameters(self, parameters):
        """Modify the values and properties of parameters before internal
        validation is performed.  This method is called whenever a parameter
        has been changed."""
        return

    def updateMessages(self, parameters):
        """Modify the messages created by internal validation for each tool
        parameter.  This method is called after internal validation."""
        return
    
    def create_max_heap(self, arr):
        heap = []
        for i in range(arr.shape[0]):
            for j in range(arr.shape[1]):
                heapq.heappush(heap, (-arr[i, j], i, j))
        return heap
    
    def trace_flow_one_step(self, flowdir_value, i0, j0):
    
        fdir_arc = {1: (0, 1), 2: (1, 1), 4: (1, 0), 8: (1, -1), 
                    16: (0, -1), 32: (-1, -1), 64: (-1, 0), 128: (-1, 1)}

        if flowdir_value == 0:
            i1 = np.nan; j1 = np.nan
        elif flowdir_value in (1, 2, 4, 8, 16, 32, 64, 128):
            i1 = i0 + fdir_arc[flowdir_value][0]
            j1 = j0 + fdir_arc[flowdir_value][1]
        return i1, j1
    
    def trace_erosion_cut(self, flowdir_array, flowdir_nodata_value, 
                      erosion_cut_array,
                      i_start, j_start, erosion_cut_value):
    
        nrows = flowdir_array.shape[0]
        ncols = flowdir_array.shape[1]
        i, j = i_start, j_start

        while True:
            if (i < 0 or j < 0 or i >= nrows or j >= ncols): break
            if erosion_cut_array[i, j] > erosion_cut_value: break
            erosion_cut_array[i, j] = erosion_cut_value
            if flowdir_array[i, j] == flowdir_nodata_value: break
            i, j = self.trace_flow_one_step(flowdir_array[i, j], i, j)

    def calculate_mean_erosion_cut(self, DEM_input):
        # DEM_input = "dem3.tif"
        # Fill sinks
        arcpy.AddMessage('Fill in sinks')
        DEM_fill = arcpy.sa.Fill(DEM_input)
        DEM_fill.save('DEM_fill')
        # Compute 'usual' flow directions
        arcpy.AddMessage('Calculating flow directions')
        flow_directions = arcpy.sa.FlowDirection(DEM_fill)
        flow_directions.save('flow_directions')
        # Compute 'usual' flow accumulation
        arcpy.AddMessage('Calculating simple flow accumulation')
        flow_accumulation_simple = arcpy.sa.FlowAccumulation(flow_directions)
        flow_accumulation_simple.save('flow_accumulation_simple')
        # Compute flow accumulation, but weights are elevation
        arcpy.AddMessage('Calculating elevation-weighted flow accumulation')
        flow_accumulation_elev_weighted = arcpy.sa.FlowAccumulation(flow_directions, DEM_fill)
        flow_accumulation_elev_weighted.save('flow_accumulation_elev_weighted')
        # Divide weighted FAcc by simple FAcc, get mean elevation within point's watershed
        arcpy.AddMessage('Calculating mean elevation at point')
        mean_elevation_at_point = (flow_accumulation_elev_weighted + DEM_input) / (flow_accumulation_simple + 1)
        mean_elevation_at_point.save('mean_elevation_at_point')
        # Derive initiation raster: extract point elevation from mean watershed elevation
        mean_erosion_cut = arcpy.sa.Minus(mean_elevation_at_point, DEM_input)
        mean_erosion_cut.save('mean_erosion_cut')
        # Remove temporary rasters
        arcpy.management.Delete('DEM_fill')
        arcpy.management.Delete('flow_accumulation_simple')
        arcpy.management.Delete('flow_accumulation_elev_weighted')
        arcpy.management.Delete('mean_elevation_at_point')

        return mean_erosion_cut, flow_directions

    def calculate_max_erosion_cut(self, flow_directions, mean_erosion_cut):
        arcpy.AddMessage('Starting calculation max erosion cut...')
        nodata_value = -1
        flowdir = arcpy.RasterToNumPyArray(flow_directions, nodata_to_value=nodata_value)
        m_er_cut = arcpy.RasterToNumPyArray(mean_erosion_cut)
        # Основная работа
        mean_erosion_cut_heap = self.create_max_heap(m_er_cut)
        len0 = len(mean_erosion_cut_heap)
        len_str = len(str(len0))
        max_erosion_cut = np.zeros_like(m_er_cut)
        while mean_erosion_cut_heap:
            element = heapq.heappop(mean_erosion_cut_heap)
            i = element[1]
            j = element[2]
            self.trace_erosion_cut(flowdir, nodata_value, max_erosion_cut, 
                            i, j, m_er_cut[i, j])
            if len(mean_erosion_cut_heap) % (10**(len_str - 2)) == 0:
                progress_string = str(len(mean_erosion_cut_heap)) + ' / ' + str(len0)
                arcpy.AddMessage("Cells left: " + progress_string)
        return max_erosion_cut

    def execute(self, parameters, messages):
        """The source code of the tool."""
        input_DEM_text = parameters[0].valueAsText
        output_erosion_cut_text = parameters[1].valueAsText

        arcpy.env.overwriteOutput = True
        arcpy.env.parallelProcessingFactor = "0"

        input_DEM = input_DEM_text
        mean_erosion_cut, flow_directions = self.calculate_mean_erosion_cut(input_DEM)
        max_erosion_cut = self.calculate_max_erosion_cut(flow_directions, mean_erosion_cut)
        mx = mean_erosion_cut.extent.XMin
        my = mean_erosion_cut.extent.YMin
        point = arcpy.Point(mx, my)
        max_erosion_cut_raster_temp = arcpy.NumPyArrayToRaster(max_erosion_cut, point,
                                                        x_cell_size = mean_erosion_cut,
                                                        y_cell_size = mean_erosion_cut
                                                        )
        dem_nodata = arcpy.sa.IsNull(input_DEM)
        max_erosion_cut_raster = arcpy.sa.SetNull(dem_nodata, max_erosion_cut_raster_temp, "VALUE = 1")
        max_erosion_cut_raster.save(output_erosion_cut_text)

        dsc = arcpy.Describe(input_DEM_text)
        coord_sys = dsc.spatialReference
        arcpy.management.DefineProjection(output_erosion_cut_text, coord_sys)

    def postExecute(self, parameters):
        """This method takes place after outputs are processed and
        added to the display."""
        return
