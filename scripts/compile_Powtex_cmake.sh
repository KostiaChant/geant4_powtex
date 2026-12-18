#!/bin/bash
#
# script to compile the Powtex application with cmake
mkdir -p build
cd build

rm -r * 

# pixi sets CONDA_PREFIX to the active environment's folder, e.g. .pixi/envs/default
cmake -DCMAKE_PREFIX_PATH="$CONDA_PREFIX" ../
echo "   "
echo "compiling Powtex.cc........"
echo "   "
make -j6
echo "  "

if [ -e Powtex ]
then
    echo "compilation ok!"
	echo "now copying the executable to the POWTEX/ directory...."
	cp Powtex ../
	echo "done!....!"
else
    echo "compilation failed!"
    exit 1
fi

cd ..



