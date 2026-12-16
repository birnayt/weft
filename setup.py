"""Build WEFT's native C++20/OpenMP platform-tagged extension module (`weft._weft_core`)."""
from __future__ import annotations
import sys
from setuptools import Extension, setup

extra_compile_args = ["-O3", "-std=c++20", "-DWEFT_PYTHON_EXTENSION"]
extra_link_args = []
if sys.platform != "darwin":
    extra_compile_args.append("-fopenmp")
    extra_link_args.append("-fopenmp")

ext_modules = [
    Extension(
        name="weft._weft_core",
        sources=["src/weft/csrc/weft_core.cpp"],
        libraries=["z"],
        language="c++",
        extra_compile_args=extra_compile_args,
        extra_link_args=extra_link_args,
    )
]

setup(ext_modules=ext_modules)
