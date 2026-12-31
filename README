<img src="migrate_logo.png" alt="Migrate logo: two populations, red and blue, with a genealogy connecting their samples" width="120">

# Migrate 6.1.140

Released December 2026

Migrate estimates effective population sizes, migration rates, divergence
times and related parameters of n populations from genetic data. It uses
coalescent theory and integrates over genealogies and mutation histories
with Markov chain Monte Carlo (Bayesian inference). Results are written to a
text outfile and to a PDF report with tables, posterior histograms and
skyline plots; the PDF is tagged for accessibility (PDF/UA-1).

Migrate 6.1 is the production line. Migrate 7 (repository migrate-7-codex)
is the modernized development line with the same input files, parmfile
options and models; bug fixes are applied to both.

Content
-------
- Installation (source code)
- When the build fails
- Data types
- Models and analyses
- Output files
- Running the examples
- Parallel runs (MPI)
- Converting data
- History, documentation, guidance
- Contact
- License


Installation (source code)
--------------------------

### What you need

| | | |
| --- | --- | --- |
| C compiler | required | gcc or clang; on macOS run `xcode-select --install` once |
| zlib | required | already present on Linux and macOS; see below if configure cannot find it |
| make | required | |
| autoconf, automake | for a git clone | not needed from a release tarball |
| MPI (Open MPI or MPICH) | optional | only for `migrate-n-mpi` |
| pkg-config | optional | makes finding zlib and a system libharu easier; nothing fails without it |

libharu, SFMT and zlib's upstream source are all in `lib/`, and there are no
git submodules: a plain `git clone` gives a complete, buildable tree.
libharu is built from `lib/haru`, the copy kept in libharu-pdfua
(https://github.com/pbeerli/libharu-pdfua), which fixes the Unicode mapping
the tagged (PDF/UA-1) reports need; `./configure --with-system-libhpdf`
links a system libharu instead, after checking that it has this fix.
`lib/zlib` is upstream zlib kept for reference only — **the build does not
compile it**, so it uses the zlib your system provides.

Linux and macOS are supported. On Windows, build and run migrate in WSL2 (for
example with Ubuntu: `wsl --install -d Ubuntu`) with the instructions for
Linux. There is no native Windows build: MinGW, including the UCRT64 and
MINGW64 environments of MSYS2, lacks Unix functions migrate needs, and
configure stops there.

### Building

    git clone https://github.com/pbeerli/migrate-5.0.7.git
    cd migrate-5.0.7
    autoreconf -i
    ./configure
    make

From a release tarball, skip `autoreconf -i` — `configure` is already there.

`configure` ends with a summary. Read it; it is the quickest way to see what
you are actually about to build:

      migrate 6.1.140 is configured:

        C compiler .............. gcc -O3 -DNDEBUG
        install prefix .......... /usr/local
        zlib .................... yes (-lz)
        libharu (PDF report) .... bundled lib/haru
        migrate-n-mpi ........... yes (mpicc)

      Now run: make

`make` then creates `src/migrate-n`, and `src/migrate-n-mpi` as well when the
summary says so. You can run both straight out of `src/`; installing is
optional:

    sudo make install                      # into /usr/local/bin

or, without administrator rights:

    ./configure --prefix=$HOME && make && make install    # into $HOME/bin

### Useful configure options

| Option | Effect |
| --- | --- |
| `--prefix=DIR` | install under DIR instead of /usr/local |
| `--disable-mpi` | do not build `migrate-n-mpi` even if an MPI compiler is present |
| `MPICC=/path/to/mpicc` | use a particular MPI wrapper (clusters usually need this) |
| `--without-zlib` | build without zlib; gzipped files can then not be read or written |
| `--enable-debug` | `-g -Wall -DDEBUG` and AddressSanitizer instead of `-O3` |
| `--with-system-libhpdf` | link a system libharu instead of the bundled one, after checking it has the /ToUnicode fix |

MPI is optional and detected, not assumed. If no MPI compiler is found,
`configure` says `migrate-n-mpi ... no` and `make` builds the serial program
only. On a cluster, name the cluster's wrapper explicitly:

    ./configure MPICC=/opt/openmpi/bin/mpicc


When the build fails
--------------------

**`configure: error: zlib was not found`** — install the development package:
`sudo apt-get install zlib1g-dev` (Ubuntu/Debian), `sudo dnf install
zlib-devel` (Fedora/RHEL), or on macOS `xcode-select --install`, which puts
zlib in the SDK. Having `lib/zlib` in the source tree does not help: that is
upstream source kept for reference and is never compiled. If you genuinely
have no zlib, `./configure --without-zlib` builds without it.

**`PKG_CHECK_MODULES: command not found`, or `autoreconf` warning `macro
'PKG_CHECK_MODULES' not found in library`** — pkg-config's m4 macros are not
installed. Since 6.1.127 this is survivable: configure falls back to a direct
check for `zlib.h` and `-lz`. On an older version, install pkg-config
(`brew install pkg-config`, `sudo apt-get install pkg-config`) and run
`autoreconf -i` again.

**`mpicc: command not found` during `make`** — versions before 6.1.127 always
tried to build `migrate-n-mpi` and failed at the link step on machines
without MPI. Either install MPI, or use `./configure --disable-mpi`, or
upgrade.

**macOS: `zlib.h` or `stdio.h` not found, or no compiler at all** — the
Command Line Tools are missing or stale:

    xcode-select --install
    sudo xcode-select --reset        # if they are installed but not found

**macOS on Apple Silicon: headers from `/usr/local/include`, or a `mpicc`
that builds nothing that runs** — Homebrew on Apple Silicon installs into
`/opt/homebrew`, so anything in `/usr/local` is usually left over from an
Intel Mac, carried across by Migration Assistant or by an old Homebrew. The
compiler searches `/usr/local/include` *before* the SDK, so a stray
`stdlib.h` there shadows the real one, and warnings such as "pointer is
missing a nullability type specifier" naming a file under
`/usr/local/include` are the giveaway. Check which header is really used:

    echo '#include <stdlib.h>' | cc -E -xc - | grep -m3 'stdlib\.h"'

A healthy machine names only a path inside `MacOSX.sdk`. An Intel-era
`/usr/local/lib` is the same hazard at link time, and an Intel `mpicc` in
`/usr/local/bin` will be detected and then produce a binary for the wrong
architecture. Test it reversibly before deleting anything:

    sudo mv /usr/local/include /usr/local/include.disabled

and move it back if that was not the cause. `file /usr/local/lib/*.dylib`
reporting `x86_64` confirms the machine inherited an Intel `/usr/local`.

**macOS with Homebrew: configure finds nothing even though you installed it**
— Homebrew on Apple Silicon lives in `/opt/homebrew`, which is not on a
default `PATH` for non-login shells, and its zlib is keg-only. If you want
pkg-config to see it:

    export PATH=/opt/homebrew/bin:$PATH
    export PKG_CONFIG_PATH=/opt/homebrew/opt/zlib/lib/pkgconfig

This is rarely needed — the SDK's own zlib is found without it.

**Cluster: `configure` finds the wrong MPI, or `mpicc` itself fails to run**
— MPI wrappers often need their own library path. Check first that the
wrapper works at all (`mpicc --version`); if it reports a missing shared
library, add that library directory to `LD_LIBRARY_PATH`. On FSU's RCC
cluster, for example, Open MPI 4.1.6 needs both its own `lib64` and
`/opt/rcc/gnu-13.2.0/lib64` (for `libhwloc`) before `mpicc` will run, and
before configure can detect MPI.

**A stale build directory** — `make distclean` and starting over fixes most
confusing states. After changing `configure.ac` or a `Makefile.am`, re-run
`autoreconf -i`.

If none of this helps, send me the output of `./configure` together with
your operating system and compiler version; see Contact below.


Data types
----------
- DNA sequences: finite-sites models from JC69 to Tamura-Nei (JC69, K2P,
  F81, F84, HKY, TN93), with gamma-distributed rate variation among sites
  and optional estimation of sequencing error.
- SNP data (linked SNPs derived from sequences; for resequencing data the
  full sequences are usually the better choice).
- Microsatellites: Brownian motion approximation or stepwise mutation
  model (the stepwise model is slow); repeat numbers or fragment lengths.
- Electrophoretic/allelic data (infinite allele model).
- Unphased diploid data: haplotype phases can be integrated over
  (haplotyping; use heating); phased-infile=YES:filename writes the infile
  with the most probable phase of every individual and locus.


Models and analyses
-------------------
- Structured coalescent: mutation-scaled population sizes (Theta) and
  immigration rates (M) for a full or custom migration matrix (fixed,
  symmetric or tied parameters), n-island models and geographic distance.
- Population divergence (split times) with or without migration; split
  times follow the population tree (divergence-order=TREE, default), are
  unordered (NONE) or ranked by age (RANK). Migration into or out of a
  daughter population starts only at its split.
- Population growth.
- Fractional (Mittag-Leffler) coalescent: one alpha per population for
  environmentally heterogeneous reproduction; time scale chosen with
  mittag-leffler-scale=SITE|LOCUS|INVARIANT (default INVARIANT).
- Skyline plots of parameters through time: skyline=YES reports the
  maximum-likelihood value of Theta and M in each time bin given the
  sampled genealogies; skyline=PARAM estimates piecewise-constant
  multipliers of Theta and M.
- Dated samples (tip dates) with a mutation rate per generation and
  generations per year.
- Rate variation among loci, inheritance scalars (e.g. mtDNA, X, Y).
- Priors per parameter: uniform, log-uniform, exponential, gamma, normal,
  beta, multiplier, and windowed versions of exponential, gamma, normal
  and beta.
- Assignment of individuals to populations.
- Multi-locus combination: 'All' (product of per-locus posteriors) and
  'Joint' (joint combination with Monte Carlo error).
- Marginal likelihoods for Bayes factor model comparison (thermodynamic
  integration with Bezier correction, stepping stone, harmonic mean); use
  static heating (heating=YES:1:LINEAR:N, POWER:N, or POWER:N:SHAPE with
  beta = x^(1/SHAPE), SHAPE 0.3 = POWER, 1 = LINEAR) for model comparison.
- Convergence diagnostics: effective sample sizes (batch means), the
  Gelman-Rubin statistic across replicates, and a convergence table per
  locus: the replicates, each from its own random tree, are compared on the
  parameters and on the trees (split R-hat, independent samples, burn-in),
  and loci that fail are marked. It needs replicates (replicate=YES:10).
- Relabeling/merging of populations and random subsets of individuals.


Output files
------------
- outfile: text report with all tables.
- outfile.pdf: the same report with posterior histograms and skyline plots,
  tagged PDF (PDF/UA-1).
- Optional files, set in the parmfile: bayes-file and bayes-allfile
  (posterior samples), mig-histogram (migration-event histograms, and with
  skyline the skyline file), print-tree (genealogies) and logfile.
- Input: parmfile (all options; the menu can save it), infile (data),
  and optionally tipdate-file and distfile.
- The infile starts with the number of populations, the number of loci and a
  title, optionally with a letter for the datatype in front (S 3 10 title).
  Lines that start with # are comments and may also come before this line.
  Other formats (FASTA, NEXUS, PHYLIP, ...) are not read: migrate stops with
  a message.


Running the examples
--------------------
The example directory contains data sets with matching parmfiles
(twoswisstowns, assign, gap, hapmap, msat, snp). For example:

    cd example
    ../src/migrate-n parmfile.twoswisstowns -nomenu

Without -nomenu migrate starts with an interactive menu. Start with a small
data set and a simple model before running large analyses (see GUIDANCE).


Parallel runs (MPI)
-------------------
migrate-n-mpi distributes loci (and replicates) over MPI processes:

    mpirun -np 11 migrate-n-mpi parmfile -nomenu

One process is the master; more workers than loci times replicates are not
used. The largest loci are sent out first. On clusters, compile with the
cluster's mpicc (./configure MPICC=/path/to/mpicc).


Converting data
---------------
The contribution directory has conversion scripts, among them
vcf2mig.py (VCF to migrate format; see python vcf2mig.py --help),
structure2mig.py, mig2snp.py, fasta2genotype.py and stacks2migrate.py.


History, documentation, guidance
--------------------------------
- HISTORY lists bug fixes and new features by version.
- GUIDANCE gives advice when migrate does not deliver the answers you
  expect.
- The manual (migratedoc.pdf), tutorials and step-by-step cookbooks are
  available from https://peterbeerli.com/software/migrate/


Contact
-------
Peter Beerli
beerli@fsu.edu
or migrate-support@googlegroups.com


License
-------
Copyright 1997-2026 Peter Beerli

MIT open source license:

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
of the Software, and to permit persons to whom the Software is furnished to do
so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies
or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED,
INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A
PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF
CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE
OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

Last update: December 30, 2026
