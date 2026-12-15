"""Render the figures of the ParaView tutorial from a DES run, without a window.

Run from the run directory, after "2vtk.py -u result3":
    pvbatch make_figures.py
or paste the lines into ParaView's Python Shell (View > Python Shell).
Writes plastic-strain.png, strain-rate.png, horizons.png and profile.png.
"""
from paraview.simple import *

series = OpenDataFile("result3.save.vtkhdf.series")   # the frames, with their times in years
last = series.TimestepValues[-1]
mesh = ExtractBlock(Input=series, Selectors=["//grid"])        # the mesh, not the markers
GetAnimationScene().AnimationTime = last

view = CreateView("RenderView")
view.ViewSize = [1400, 520]
view.OrientationAxesVisibility = 0
view.Background = [1, 1, 1]
view.UseColorPaletteForBackground = 0


def frame(cell_field, rng, name, edges=False, log=False, cmap="Viridis"):
    shown = Show(mesh, view)
    shown.Representation = "Surface With Edges" if edges else "Surface"
    shown.EdgeColor = [0.85, 0.85, 0.85]
    ColorBy(shown, ("CELLS", cell_field))
    lut = GetColorTransferFunction(cell_field)
    lut.ApplyPreset(cmap, True)
    lut.RescaleTransferFunction(*rng)
    bar = GetScalarBar(lut, view)
    bar.Title, bar.ComponentTitle = cell_field, ""
    bar.TitleColor = bar.LabelColor = [0, 0, 0]
    bar.Orientation = "Horizontal"
    bar.WindowLocation = "Lower Right Corner"
    bar.ScalarBarLength = 0.3
    bar.RangeLabelFormat = "{:.1f}"
    shown.SetScalarBarVisibility(view, True)
    view.CameraPosition = [50e3, -5e3, 1e5]
    view.CameraFocalPoint = [50e3, -5e3, 0]
    view.CameraViewUp = [0, 1, 0]
    view.CameraParallelProjection = 1
    view.CameraParallelScale = 9e3
    return shown


# 1. Plastic strain on the mesh: the fault and the refined elements around it.
s = frame("plastic strain", (0, 2), "plastic strain", edges=True)
SaveScreenshot("plastic-strain.png", view, ImageResolution=[1400, 520])
Hide(mesh, view)

# 2. Strain rate (log10 of its second invariant) with velocity arrows.
s = frame("strain-rate II log10", (-15.5, -13), "strain-rate", cmap="Inferno")
arrows = Glyph(Input=mesh, GlyphType="Arrow")
arrows.OrientationArray = ["POINTS", "velocity"]
arrows.ScaleArray = ["POINTS", "velocity"]
arrows.ScaleFactor = 0.8e12          # 1e-9 m/s becomes a 0.8 km arrow
arrows.GlyphMode = "Every Nth Point"
arrows.Stride = 3
a = Show(arrows, view)
a.ColorArrayName = ['POINTS', '']    # a solid colour
a.AmbientColor = a.DiffuseColor = [0.2, 0.6, 1.0]
SaveScreenshot("strain-rate.png", view, ImageResolution=[1400, 520])
Hide(arrows, view)
Hide(mesh, view)

# 3. Horizons: lines that were horizontal at the start ("horizon" = initial depth).
s = frame("plastic strain", (0, 2), "plastic strain")
lines = Contour(Input=mesh, ContourBy=["POINTS", "horizon"], Isosurfaces=[-1e3 * k for k in range(1, 10)])
c = Show(lines, view)
c.ColorArrayName = ['POINTS', '']
c.AmbientColor = c.DiffuseColor = [1, 1, 1]
c.LineWidth = 2
SaveScreenshot("horizons.png", view, ImageResolution=[1400, 520])

# 4. A profile across the fault at 3 km depth, at three times.
line = PlotOverLine(Input=CellDatatoPointData(Input=mesh))   # cell values, averaged to the nodes
line.Point1, line.Point2 = [30e3, -3e3, 0], [70e3, -3e3, 0]
chart = CreateView("XYChartView")
chart.ViewSize = [900, 450]
chart.BottomAxisTitle = "x (m)"
chart.LeftAxisTitle = "log10 strain rate (1/s)"
colours = ([0.6, 0.8, 1.0], [0.2, 0.5, 0.9], [0.0, 0.1, 0.4])
for t, colour in zip((series.TimestepValues[10], series.TimestepValues[20], last), colours):
    fixed = ForceTime(Input=line, ForcedTime=t, IgnorePipelineTime=1)
    p = Show(fixed, chart)
    p.UseIndexForXAxis = 0
    p.XArrayName = "Points_X"
    p.SeriesVisibility = ["strain-rate II log10"]
    p.SeriesLabel = ["strain-rate II log10", f"{t/1e3:.0f} kyr"]
    p.SeriesColor = ["strain-rate II log10"] + [str(c) for c in colour]
    p.SeriesLineThickness = ["strain-rate II log10", "2"]
SaveScreenshot("profile.png", chart, ImageResolution=[900, 450])
