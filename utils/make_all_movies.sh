#!/bin/bash
# Run from model_name directory
# Usage: bash ../../../../utils/make_all_movies.sh <framerate>
# Calls make_movie_in_directory.sh
#
# Safe to run at any time:
# - runs whose Slurm job is still pending/running (job name = run folder name, see new_run.sh)
#   are skipped, so no partial movies are made;
# - an existing movie is remade when the folder has pictures newer than the movie
#   (e.g. a partial movie from before this check, or a restarted run).
FRAMERATE=${1:-10}
SCRIPT_DIR="$(dirname "$(realpath "$0")")"

ACTIVE_JOBS=$(squeue -h -u "$USER" -o "%j" 2>/dev/null)

for version_dir in */; do
    # Skip top-level movies folder
    [ "$version_dir" = "movies/" ] && continue

    version=${version_dir%/}
    if grep -qxF "$version" <<< "$ACTIVE_JOBS"; then
        echo "Skipping $version (Slurm job still pending/running)"
        continue
    fi

    for fig_dir in "${version_dir}full" "${version_dir}zoom"; do
        if [ -d "$fig_dir" ] && ls "$fig_dir"/*.png 2>/dev/null | grep -q .; then
            FOLDERNAME=$(basename "$fig_dir")
            MOVIE="${version_dir}movies/${FOLDERNAME}_${FRAMERATE}.mp4"
            if [ -f "$MOVIE" ] && [ -z "$(find "$fig_dir" -maxdepth 1 -name '*.png' -newer "$MOVIE" -print -quit)" ]; then
                echo "Skipping $fig_dir (movie up to date)"
                continue
            fi
            echo "Making movie for: $fig_dir"
            cd "$fig_dir"
            bash "$SCRIPT_DIR/make_movie_in_directory.sh" "$FRAMERATE"
            cd - > /dev/null
        fi
    done
done
