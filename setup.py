import os
import re
from setuptools import setup, find_packages

# from setuptools.extension import Extension

here = os.path.abspath(os.path.dirname(__file__))
try:
    README = open(os.path.join(here, 'README.rst')).read()
except IOError:
    README = ''

# Read the version without importing the package (which would require rdkit at build time)
with open(os.path.join(here, 'sygma', '__init__.py')) as f:
    __version__ = re.search(r"__version__ = '([^']+)'", f.read()).group(1)

setup(
    name='SyGMa',
    version=__version__,
    license='GPL',
    author='Lars Ridder',
    author_email='lars.ridder@esciencecenter.nl',
    url='https://github.com/ridderl/sygma',
    description='Systematic Generation of potential MetAbolites',
    long_description=README,
    classifiers=["Intended Audience :: Science/Research",
                 "Environment :: Console",
                 "Natural Language :: English",
                 "Operating System :: OS Independent",
                 "Topic :: Scientific/Engineering :: Chemistry",
                 "Programming Language :: Python :: 3",
                 ],
    packages=find_packages(),
    python_requires='>=3.9',
    install_requires=['rdkit'],
    package_data={'sygma': ['rules/*.txt']},
    entry_points={'console_scripts': ['sygma = sygma.script:main']}
)
