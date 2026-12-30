import os

import setuptools

_HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(_HERE, "README.md"), "r", encoding="utf-8") as fh:
    long_description = fh.read()

setuptools.setup(
    name="nPhase",
    author="Omar Abou Saada",
    author_email="omaroakheart@gmail.com",
    description="nPhase is a command line ploidy agnostic phasing pipeline and algorithm which phases samples of any ploidy with sequence alignment of long and short read data to a reference sequence.",
    long_description=long_description,
    long_description_content_type="text/markdown",
    url="https://github.com/OmarOakheart/nPhase",
    entry_points = {
        'console_scripts': [
            'nphase = bin.nPhasePipeline:main'
        ]
    },
    packages=setuptools.find_packages(exclude=["tests", "tests.*", "conda-recipe", "conda-recipe.*"]),
    install_requires=["plotnine", "sortedcontainers", "pandas", "matplotlib"],
    classifiers=[
        "Programming Language :: Python :: 3.8",
        "License :: OSI Approved :: GNU General Public License v3 (GPLv3)",
        "Operating System :: OS Independent",
        "Development Status :: 5 - Production/Stable",
        "Topic :: Scientific/Engineering :: Bio-Informatics"
    ],
    python_requires='>=3.8',
)

