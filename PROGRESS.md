# Progress

Stage 0: I set up the project folders, the virtual environment, the settings file and a first simple test.

Stage 1: I wrote a simulator that makes test DNA with known mutations and noisy reads, and helper code for DNA strings and files.

Stage 2: I removed duplicate reads and used a minimizer index to find read pairs that may overlap, without comparing all pairs.

Stage 3: I checked each candidate pair with a banded edit distance alignment, so overlaps with sequencing errors are still found.

Stage 4: I built the overlap graph and made it simpler by removing shortcut edges, weak edges, tips and bubbles.

Stage 5: I walked through the graph to build the contigs and stopped at repeats, so no wrong pieces were joined.

Stage 6: I fixed the sequencing errors with a quality-weighted vote of all reads and found the mutations by comparing with the reference.

Stage 7: I joined all steps into one command that also measures the time and memory of each step and writes a report.

Stage 8: I compared the results with the true genome and the true mutations to measure accuracy, edit distance, precision and recall.

Stage 9: I ran the program on bigger and bigger data and with different settings, and saved tables and plots of time, memory and accuracy.


Stage 10: I wrote the README, the check of every project requirement with its evidence, and the time and memory complexity of every algorithm.