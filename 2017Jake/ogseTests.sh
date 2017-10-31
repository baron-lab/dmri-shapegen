#!/bin/bash

# Free diffusion test
datasynth -walkers 10000 -tmax 100000 -voxels 1 -schemefile ST.scheme -initial uniform -substrate empty
