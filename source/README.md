# Drawing code for Fluted, Cloud and Hollow

Each `.c` file draws one frame: `gcc -O3 -march=native -ffast-math -fopenmp <file>.c -lm`, then
`./fluted W H samples frame 72 out.ppm`, `./cloud W H frame 72 out.ppm`, `./hollow W H samples frame 72 out.ppm`.
The `_opacity` twins draw how solid each point is, which `make_files.py` uses for the see-through stills and page loops.
`make_gif.py` makes the email GIFs. The two Python files keep the short folder names used when they were made
(r = Fluted, c = Cloud, t = Hollow) and expect the frames in `fr/`, `cov/` and `big/`.
