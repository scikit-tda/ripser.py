import platform
import re

import numpy
from Cython.Build import cythonize
from setuptools import Extension, setup


def get_version():
    VERSIONFILE = "src/ripser/_version.py"
    verstrline = open(VERSIONFILE, "rt").read()
    VSRE = r"^__version__ = ['\"]([^'\"]*)['\"]"
    mo = re.search(VSRE, verstrline, re.M)
    if mo:
        return mo.group(1)
    else:
        raise RuntimeError("Unable to find version string in %s." % (VERSIONFILE,))


extra_compile_args = ["-O3", "-D_hypot=hypot"]
extra_link_args = []

if platform.system() == "Windows":
    extra_compile_args.extend(
        [
            # Supported by Visual C++ >=14.1
            "/std:c++14"
        ]
    )
elif platform.system() == "Darwin":
    extra_compile_args.extend(["-std=c++11", "-mmacosx-version-min=10.9"])
    extra_link_args.extend(["-stdlib=libc++", "-mmacosx-version-min=10.9"])
else:
    extra_compile_args.extend(["-std=c++11", "-fno-semantic-interposition"])

macros = [("USE_COEFFICIENTS", 1), ("NDEBUG", 1), ("ASSEMBLE_REDUCTION_MATRIX", 1)]

ext_modules = Extension(
    "pyRipser",
    sources=["src/ripser/pyRipser.pyx"],
    include_dirs=[numpy.get_include()],
    define_macros=macros,
    extra_compile_args=extra_compile_args,
    extra_link_args=extra_link_args,
    language="c++",
)


setup(
    ext_modules=cythonize(ext_modules),
    version=get_version(),
)
