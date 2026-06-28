from setuptools import setup, find_packages

setup(
    name="blastpno",
    version="0.1.0",
    author="Your Name",
    author_email="your.email@example.com",
    description="A modular pipeline for orthogroup knowledge extraction and divergence analysis.",
    packages=find_packages(),
    install_requires=[
        "pandas",
        "numpy",
        "scipy",
        "biopython",
        "tqdm",
        "pyrodigal"
    ],
    entry_points={
        "console_scripts": [
            "blastpno=blastpno.cli:main",
        ],
    },
    python_requires=">=3.10",
)