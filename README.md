# ProFit (R package)

<!-- badges: start -->
![R-CMD-check](https://github.com/ICRAR/ProFit/workflows/R-CMD-check/badge.svg)
<!-- badges: end -->

## Synopsis

Get data / Define model / ??? / ProFit!

ProFit is a Bayesian galaxy fitting tool that uses a fast C++ image generation library and a flexible interface to a large number of likelihood samplers.

## Installation

### Getting ProFit

Installing ProFit from source:

```R
install.packages('remotes')
library(remotes)
install_github("ICRAR/ProFit")
library(ProFit)
```

#### Package Dependencies

The above should also install the required packages. If you have trouble with this you can try installing the required packages manually first and then retry the installation for **ProFit**:

```R
install.packages(c('fftw', 'R2Cuba', 'RColorBrewer', 'LaplacesDemon', 'imager', 'magicaxis', 'FITSio', 'data.table'))
install.packages('devtools')
library(devtools)
install_github("ICRAR/ProFit")
```

Note that the R package `fftw` (listed above) is unrelated to the optional native **FFTW** support described below: it is only used by the pure-R `FFTWconv` method of `profitConvolvePSF()` and `profitBenchmarkConv()`. Installing it does not enable FFTW convolution inside ProFit.

Linux users might also need to install some non-standard graphics libraries (depending on your install). If you do not have them already, you should look to install **Cairo**, **jpeg** and **tiff** libraries (these are apparently technically not entirely free, hence not coming by default on some strictly open source Linux variants). For **Cairo** you might need to install the development version, so check this if you are having issues.

#### Optional: native FFTW support

The FFT convolver is usually the fastest way to convolve with a PSF, and `profitSetupData()` selects it automatically once the PSF is at least 15x15 pixels in area (typically 1.5-20x faster than brute force). It is compiled in only if the FFTW library is found at install time; ProFit works without it, but falls back to brute-force convolution.

Install the FFTW development files before installing ProFit:

| Platform | Command |
|----------|---------|
| Debian / Ubuntu | `sudo apt-get install libfftw3-dev` |
| Fedora / RHEL | `sudo dnf install fftw-devel` (plus the OpenMP subpackage for threaded FFT) |
| macOS (Homebrew) | `brew install fftw` |
| Windows | Not available; Windows builds are always without FFTW |

FFTW is detected by compiling and linking against `<fftw3.h>` and `-lfftw3`, using only the compiler's default search path, so the library must be installed in a standard location (or its prefix put on the search path via `CPPFLAGS` and `LDFLAGS` in `~/.R/Makevars`). This matters on Apple Silicon, where Homebrew installs to `/opt/homebrew` rather than `/usr/local`:

```
CPPFLAGS += -I/opt/homebrew/include
LDFLAGS += -L/opt/homebrew/lib
```

Threaded FFTW is enabled as an extra when the FFTW OpenMP library (`libfftw3_omp`) is also found **and** ProFit itself is built with OpenMP support. Setting `PROFIT_NO_FFTW=1` in the environment skips FFTW detection entirely.

Once installed, check the available convolvers with:

```R
profitHasFFTW()
profitAvailableConvolvers()
```

Assuming this has all installed successfully, you should now be able to load **ProFit** within R with the usual:

```R
library(ProFit)
```

## Code Example

```R
modellist = list(
  sersic = list(
    xcen   = c(180, 60),
    ycen   = c(90, 10),
    mag = c(15, 13),
    re  = c(14, 5),
    nser  = c(3, 10),
    ang  = c(46, 80),
    axrat  = c(0.4, 0.6),
    box = c(0.5,-0.5)
  ),
  pointsource = list(
    xcen   = c(34,10,150),
    ycen   = c(74,120,130),
    mag = c(10,13,16)
  ),
  sky = list(
    bg = 3e-12
  )
)
```

Without a PSF provided only the extended sources are shown, with no convolution:

```R
magimage(profitMakeModel(modellist=modellist, dim=c(200,200)))
```

With a PSF provided the PSFs are displayed and the extended sources are convolved with the PSF:

```R
magimage(profitMakeModel(modellist=modellist, psf=profitMakePointSource(), dim=c(200,200)))
```

To find more long-form examples, including complicated fitting use-cases, please check the vignettes provided. You can browse these with:

```R
browseVignettes('ProFit')
```

Or if that does not work they are all hosted externally at <http://rpubs.com/asgr/>

## Motivation

This package is designed to offer a fully featured Bayesian interface to galaxy model fitting (also called profiling). It mostly uses the same standard inputs as other popular codes (e.g. GALFIT) but can use complex priors and a number of likelihoods.

## Contributors

A.S.G. Robotham, D. Taranu, R. Tobar

To see where our efforts have gone, check out our gource video!

<https://www.dropbox.com/s/75kdcx57cwka01m/gource_comp.mp4?dl=0>

## License

LGPL-3
