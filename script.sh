#!/bin/bash
# Idealized cells with 0, 1 and 2 nuclei, and spatially varying cells with
# 0, 1 and 2 nuclei. All six runs go in parallel.
# Change ECM_WIDTH to try other ECM thicknesses (0 = no ECM).

ECM_WIDTH=1.0

for nuclei in 0 1 2
do
	python generate_geometry.py --cell-id 0 --num-nuclei $nuclei --idealized --ecm-width $ECM_WIDTH &
	python generate_geometry.py --cell-id 1 --num-nuclei $nuclei --ecm-width $ECM_WIDTH &
done

wait
