"""Run SPARTA's tools/paraview/grid2paraview.py with plain python3 (no pvpython).

grid2paraview.py asks VTK for the global multi-process controller, which only
pvpython/pvbatch install; under plain python3 it is None and the script crashes
before reading its arguments. This installs VTK's serial (one-process) controller
and then runs the unmodified tool with the same arguments.

Usage: /usr/bin/python3 sparta/grid2paraview_serial.py GRID_DESC OUTPUT -r dump.grid.*
"""
import os
import runpy
import sys

import vtk

tools = os.environ.get("SPARTA_TOOLS") or os.path.expanduser("~/spartaPlume-build/sparta-24Sep2025/tools")
script = os.path.join(tools, "paraview", "grid2paraview.py")
if not os.path.isfile(script):
    sys.exit(f"grid2paraview.py not found at {script}: run sparta/build.sh, or set SPARTA_TOOLS")

# Keep a Python reference: VTK does not hold one, and a temporary would be freed at once.
CONTROLLER = vtk.vtkDummyController()
vtk.vtkMultiProcessController.SetGlobalController(CONTROLLER)
sys.argv = [script, *sys.argv[1:]]
runpy.run_path(script, run_name="__main__")
