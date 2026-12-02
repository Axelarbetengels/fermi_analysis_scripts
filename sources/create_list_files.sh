#!/bin/bash

for dir in */; do
    data_dir="${dir}Data"
    mkdir -p "$data_dir"
    find "$dir" -maxdepth 2 -type f -name '*PH*.fits' -printf '%f\n' | while read -r file; do
        echo "$PWD/$data_dir/$file"
    done > "${dir%/}/${dir%/}.txt"
done

for dir in */; do

    data_dir="${dir}Data"
    mkdir -p "$data_dir"

    for item in "$dir"*; do
        [ -e "$item" ] || continue

        [ "$(basename "$item")" = "Data" ] && continue
        [ "$(basename "$item")" = "source_model" ] && continue

        mv "$item" "$data_dir/"
    done
done
