====================
AutoProf Parameters
====================

Here we list all parameters used in the built-in AutoProf methods. The parameters are listed alphabetically for easy searching. For further information, links are included to the individual methods which use these parameters.

ap_axialprof_pa (float, default 0)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Axial_Profiles.Axial_Profiles`

**Description**

user set position angle at which to align the axial profiles
relative to the global position angle+90, in degrees. A common
choice would be "90" which would then sample along the
semi-major axis instead of the semi-minor axis.

ap_background_speedup (int, default 1)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Background.Background_Mode`
- :func:`~autoprof.pipeline_steps.Background.Background_Basic`

**Description**

For large images, this can be millions of pixels, which is not
really needed to achieve an accurate background level, the user
can provide a positive integer factor by which to reduce the
number of pixels used in the calculation.

ap_background_unsharp_lowpass (int, default 3)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Background.Background_Unsharp`

**Description**

User provided FFT coefficient cutoff for constructing unsharp image.

ap_badpixel_exact (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Mask.Bad_Pixel_Mask`

**Description**

flux value that corresponds to a precise bad pixel flag, all
values equal to *ap_badpixel_exact* will be masked if using the
*Bad_Pixel_Mask* pipeline method.

ap_badpixel_high (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Mask.Bad_Pixel_Mask`

**Description**

flux value that corresponds to a saturated pixel or bad pixel
flag, all values above *ap_badpixel_high* will be masked if
using the *Bad_Pixel_Mask* pipeline method.

ap_badpixel_low (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Mask.Bad_Pixel_Mask`

**Description**

flux value that corresponds to a bad pixel flag, all values
below *ap_badpixel_low* will be masked if using the
*Bad_Pixel_Mask* pipeline method.

ap_centeringring (int, default 50)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Center.Center_2DGaussian`
- :func:`~autoprof.pipeline_steps.Center.Center_1DGaussian`
- :func:`~autoprof.pipeline_steps.Center.Center_OfMass`
- :func:`~autoprof.pipeline_steps.Center.Center_HillClimb`
- :func:`~autoprof.pipeline_steps.Center.Center_HillClimb_mean`

**Description**

Size of ring to use when finding galaxy center, in units of
PSF. Larger rings will give the 2D fit more data to work with
and allow for the starting position to be further from the true
galaxy center.  Smaller rings will include fewer spurious
objects, and can stop the 2D fit from being distracted by larger
nearby objects/galaxies.

ap_ellipsemodel_replacemaskedpixels (bool, default False)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Ellipse_Model.EllipseModel`

**Description**

If True, a new galaxy image will be generated with masked pixels
replaced by the ellipse model values.

ap_ellipsemodel_resolution (float, default 1)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Ellipse_Model.EllipseModel`

**Description**

scale factor for the ellipse model resolution. Above 1 increases
the precision of the ellipse model (and computation time),
between 0 and 1 decreases the resolution (and computation
time). Note that the ellipse model resolution is defined
logarithmically, so the center will always be more resolved

ap_extractfull (bool, default False)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`

**Description**

Tells AutoProf to extend the isophotal solution to the edge of
the image. Limited by *ap_sampleendR* and *ap_truncate_evaluation*.

ap_fit_limit (float, default 1)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Initialize.Isophote_Initialize`
- :func:`~autoprof.pipeline_steps.Isophote_Initialize.Isophote_Initialize_mean`
- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FixedPhase`
- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`
- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_mean`

**Description**

Brightness limit in units of pixel background RMS; smaller values extend fitting
farther out. Grid selection checks from the innermost radius and excludes the
first below-threshold radius, even inside the outermost initialization anchor.
This check uses the initial geometry, before optimization. Setting
``ap_isofit_maxR`` overrides this threshold for fitting-grid selection.

ap_fluxunits (str, default "mag")
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Photutils`

**Description**

units for outputted photometry. Can either be "mag" for log
units, or "intensity" for linear units.

Native free and forced extraction integrate the light profile to obtain
``totflux`` or ``totmag``. Their errors propagate intensity errors only,
holding geometry fixed and neglecting correlations between radii.
Finite intensities, including zero and negative values, enter the integral.
Missing rows report NaN; subsequent finite rows bridge the gap by trapezoidal
integration. Gap-interpolation errors are not included. A valid central
measurement sets a linear intensity profile inside the first retained radius;
otherwise the first retained intensity is held inward. Nonpositive cumulative
flux has no magnitude.
``Nsamples`` counts retained samples; ``rejected_samples`` counts masked, invalid
and clipped samples. Line counts refer to sampled positions; band counts to pixels.

ap_forced_use_sampling_method (bool, default True)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`

**Description**

If the forcing profile has a *sampling_method* column, use it to
choose lanczos, bicubic, bilinear, nearest-neighbor, or band sampling
for each forced isophote.

ap_forcing_profile (string, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Initialize.Isophote_Init_Forced`
- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_Forced`
- :func:`~autoprof.pipeline_steps.Center.Center_Forced`

**Description**

File path to .prof file providing forced photometry PA and
ellip values to apply to *ap_image_file* (required for forced
photometry)

ap_guess_center (dict, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Plotting_Steps.Plot_Galaxy_Image`
- :func:`~autoprof.pipeline_steps.Center.Center_Forced`
- :func:`~autoprof.pipeline_steps.Center.Center_2DGaussian`
- :func:`~autoprof.pipeline_steps.Center.Center_1DGaussian`
- :func:`~autoprof.pipeline_steps.Center.Center_OfMass`
- :func:`~autoprof.pipeline_steps.Center.Center_HillClimb`
- :func:`~autoprof.pipeline_steps.Center.Center_HillClimb_mean`

**Description**

user provided starting point for center fitting. Center should
be formatted as:

.. code-block:: python

  {'x':float, 'y': float}

, where the floats are the center coordinates in pixels. If not
given, Autoprof will default to a guess of the image center.

ap_guess_psf (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.PSF.PSF_IRAF`
- :func:`~autoprof.pipeline_steps.PSF.PSF_StarFind`
- :func:`~autoprof.pipeline_steps.PSF.PSF_Image`

**Description**

Initialization value for the PSF calculation in pixels. If not
given, AutoProf will default with a guess of 1/*ap_pixscale*

ap_isoextract_interpolate_method (string, default 'bilinear')
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`

**Description**

Select method for flux interpolation on image, options are
'lanczos', 'bicubic', and 'bilinear'. Default is 'bilinear'.

ap_iso_ellip_max (float, default 0.95)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Initialize.Isophote_Initialize`
- :func:`~autoprof.pipeline_steps.Isophote_Initialize.Isophote_Initialize_mean`
- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`
- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_mean`
- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FixedPhase`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`

**Description**

Maximum fitted ellipticity (1 - b/a), strictly between 0 and 1. The default
0.95 corresponds to a minimum axis ratio b/a of 0.05. For example, set
``ap_iso_ellip_max = 0.98`` to allow axis ratios down to 0.02.

The native initializers, FFT fitters, fixed-phase fitter, fitted-geometry
uncertainty searches, and fitted-profile interpolation use [0, ap_iso_ellip_max].
Initial ellipticities outside this interval are clipped. Joint ellipticity/PA proposals
perturb the components of -ln(b/a) exp(2j PA), reflecting the magnitude
at the upper bound. This option does not constrain
the separate Photutils fitters or geometry read by forced-profile methods.

ap_iso_interpolate_start (float, default 5)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Check_Fit.Check_Fit`
- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`
- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_mean`
- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FixedPhase`
- :func:`~autoprof.pipeline_steps.Isophote_Initialize.Isophote_Initialize`
- :func:`~autoprof.pipeline_steps.Isophote_Initialize.Isophote_Initialize_mean`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`
- :func:`~autoprof.pipeline_steps.Radial_Profiles.Radial_Profiles`

**Description**

Use image interpolation for isophote samples with semi-major axis less
than this number times the PSF FWHM. This cutoff is shared by
initialization, isophote fitting, profile extraction, radial profiles,
and check-fit diagnostics. Isophote samples used by center finding always
use interpolation.
Harmonic Q2 fitting uses bilinear interpolation at every fitted radius to
propagate pixel noise consistently; this cutoff still controls its radius selection.

ap_iso_interpolate_window (int, default 3)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`

**Description**

Window size for Lanczos interpolation, default is 3, meaning 3
pixels on either side of the sample point are used for
interpolation.

ap_iso_measurecoefs (tuple, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`

**Description**

tuple indicating which fourier modes to extract along fitted
isophotes. Most common is (4,), which identifies boxy/disky
isophotes. Also common is (1,3), which identifies lopsided
galaxies. Harmonic terms are fit directly to the valid azimuthal
samples. For a fitted term
I(theta) = I_0 + A_i sin(i theta) + B_i cos(i theta), AutoProf reports
a_i = -0.5 A_i/abs(I_0) and b_i = 0.5 B_i/abs(I_0). The fit includes
every harmonic order up to the highest requested order, but only
requested orders are reported. Harmonic fitting reuses line samples
from the SB profile. After band sampling starts, it continues extracting
line samples with the last line sampling method. Not activated by default
as it adds to computation time.

ap_iso_output_sampling_method (bool, default False)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`

**Description**

Add a *sampling_method* column to the output profile. Values are
'lanczos', 'bicubic', 'bilinear', 'nearest', and 'band'.

ap_isoaverage_method (string, default 'median')
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Slice_Profiles.Slice_Profile`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`
- :func:`~autoprof.pipeline_steps.Axial_Profiles.Axial_Profiles`

**Description**

Select the method used to compute the averafge flux along an
isophote. Choose from 'mean', 'median', and 'mode'.  In general,
median is fast and robust to a few outliers. Mode is slow but
robust to more outliers. Mean is fast and accurate in low S/N
regimes where fluxes take on near integer values, but not robust
to outliers. The mean should be used along with a mask to remove
spurious objects such as foreground stars or galaxies, and
should always be used with caution.

ap_isoband_fixed (bool, default False)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`

**Description**

Use a fixed width for the size of the isobands, the width is set
by *ap_isoband_width* which now has units of pixels, the default
is 0.5 such that the full band has a width of 1 pixel.

ap_isoband_start (float, default ap_isofit_band_start)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`

**Description**

The noise level at which to begin sampling a band of pixels to
compute SB instead of sampling a line of pixels near the
isophote in units of pixel flux noise. Will never initiate band
averaging if the full band width is less than one pixel. Once initiated,
band sampling is used at all larger radii. Unless explicitly set, inherits
the fitting threshold (normally 5); a disabled fitting threshold also disables
automatic extraction bands. ``ap_isoband_start_sb`` takes precedence.

ap_isoband_start_sb (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`

**Description**

Surface-brightness level in mag arcsec^-2 at which to begin
sampling a band of pixels instead of sampling a line of pixels
near the isophote. Once initiated, band sampling is used at all larger
radii. Overrides *ap_isoband_start* if set.

ap_isoband_width (float, default automatic)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`

**Description**

When omitted, bands share harmonic-mean boundaries, as in fitting. On a
geometric grid this gives symmetric half-width ``R * step / (2 + step)``;
irregular grids retain shared boundaries but may have asymmetric bands.
Endpoint edges are reflected about the endpoint radii. For constant geometry,
shared-edge pixel centers belong to the outer band. An explicit value sets the half-width to
``ap_isoband_width * R``, or to that many pixels with ``ap_isoband_fixed=True``
(default half-width 0.5 pixels in fixed mode). A warning is logged once per
profile if consecutive requested bands overlap in radius.

ap_isoclip (bool, default False)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`

**Description**

Reject flux samples more than *ap_isoclip_nsigma* standard deviations above or
below the median during profile extraction. Aggressive clipping may bias photometry.

ap_isoclip_iterations (int, default 10)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`

**Description**

Maximum number of clipping iterations. Set to ``None`` to iterate until convergence.

ap_isoclip_nsigma (float, default 5)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`

**Description**

Number of standard deviations from the median allowed on either side.

ap_isofit_band_start (float, default 5)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`

**Description**

Use mean-sector bands below this initial background-subtracted median intensity
divided by background RMS. This choice stays fixed during
fitting. Bands use the same harmonic-mean boundaries as default extraction,
giving symmetric half-width ``R * step / (2 + step)`` on geometric grids.
Polar-angle harmonics use unmasked pixels and propagated
mean errors. Returned ``fit band lower R`` and ``fit band upper R`` give the
radial support (equal to ``fit R`` for lines). Only ordinary harmonic fits
support bands. None retains line sampling; sparse initialization stays on lines.
Harmonic fits require five valid line samples or occupied sectors, plus
angular-gap and numerical-conditioning checks.

ap_isofit_fitcoefs (tuple, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`

**Description**

Tuple of FFT coefficients to use in fitting procedure. AutoProf
will attemp to fit ellipses with these Fourier mode
perturbations. Such perturbations allow for lopsided, boxy,
disky, and other types of isophotes beyond straightforward
ellipses. Must be a tuple, not a list. Note that AutoProf will
first fit ellipses, then turn on the Fourier mode perturbations,
thus the fitting time will always be longer.

ap_isofit_fitcoefs_FFTinit (bool, default False)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`

**Description**

If True, the coefficients for the Fourier modes fitted from
ap_isofit_fitcoefs will be initialized using an FFT
decomposition along fitted elliptical isophotes. This can
improve the fit result, though it is less stable and so users
should examine the results after fitting.

ap_isofit_gain (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`

**Description**

Effective gain in electrons per image unit; must be finite and positive.
Without ``ap_isofit_rms``, add ``max(image - background, 0) / gain`` to the
background variance, using raw pixels without smoothing. Omit both options
to use background variance only. Applies to ordinary bilinear ellipse fits
with loss mode 2; a supplied total RMS map takes precedence.

ap_isofit_interpolate_method (string, default 'bilinear')
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`
- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_mean`
- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FixedPhase`
- :func:`~autoprof.pipeline_steps.Check_Fit.Check_Fit`

**Description**

Select method for flux interpolation while fitting or checking isophotes.
Options are 'lanczos', 'bicubic', and 'bilinear'.

ap_isofit_iterlimitmax (int, default 1000)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`

**Description**

Maximum number of iterations (each iteration adjusts every
isophote once) before automatically stopping optimization. For
galaxies with lots of structure (ie detailed spiral arms) more
iterations may be needed to fully fit the light distribution,
but runtime will be longer.

ap_isofit_iterlimitmin (int, default 0)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`

**Description**

Minimum number of iterations before optimization is allowed to
stop.

ap_isofit_iterstopnochange (float, default 3)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`

**Description**

For N active radii, trigger a stopping check after this value times
max(1, N - 1) consecutive unsuccessful radius updates. An accepted update
resets the counter. Larger values increase runtime; fractional values are allowed.

Ordinary ellipse fits check all active radii with guided directional searches
in joint log-q/PA coordinates, halving steps down to the fixed floor 0.15/256.
Each radius first tries the nearest active inner radius's geometry.
Any improvement resumes random fitting; an unchanged check allows stopping.
Random RMS and directional steps start at 0.15 and restart at the largest
step accepted in the check. The iteration cap still applies.
Superellipse and Fourier-shape fits use the counter-only stopping rule.

ap_isofit_losscoefs (tuple, default (2,))
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`

**Description**

Tuple of FFT coefficients to use in optimization
procedure. AutoProf will attemp to minimize the power in all
listed FFT coefficients. Must be a tuple, not a list.
Ordinary bilinear ellipse fits with mode 2 use the direct harmonic Q2 objective;
other modes retain the FFT objective.

ap_isofit_minR (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`
- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_mean`
- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FixedPhase`

**Description**

Minimum fitted semimajor axis in pixels; must be finite and positive.
None uses ``max(3, 1.5 * PSF FWHM)`` with FWHM in pixels. Independent of
initialization and extraction limits; inner flux extraction holds the
innermost fitted geometry. Sampling-quality checks still apply.

ap_isofit_maxR (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`
- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_mean`
- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FixedPhase`

**Description**

Maximum fitted semimajor axis in pixels; must be finite and positive.
Overrides ``ap_fit_limit``, retaining grid radii at or below this value.
Image bounds and coverage checks still apply. Independent of initialization
and profile-extraction limits; None retains brightness-based stopping.

ap_isofit_perturbscale_ellip (float, default 0.03)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`

**Description**

This legacy documented option is not read by the native FFT fitters.
Joint ellipticity/PA proposals use a fixed standard deviation of
0.03 in each log-q shape component. Away from circularity and the bounds,
this gives approximately 3 percent standard deviation in fractional axis-ratio
changes, rather than a fixed percentage change in ellipticity.

ap_isofit_perturbscale_pa (float, default 0.06)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`

**Description**

This legacy documented option is not read by the native FFT fitters.
Joint ellipticity/PA proposals use a fixed standard deviation of
0.03 in each log-q shape component.

ap_isofit_rms (ndarray or string, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`

**Description**

Total pixel RMS, including source noise, in the same units and shape as the
image. Supply an array or a primary-HDU FITS / NPY filename. Takes precedence
over ``ap_isofit_gain``; omit both to use background variance only.
Nonpositive/nonfinite RMS pixels are excluded.
This option applies only to ordinary bilinear ellipse fits with loss mode 2.
Covariance propagation assumes independent input-pixel noise.

ap_isofit_robustclip (float, default 0.15)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`

**Description**

Upper flux fraction clipped by the legacy FFT objective. Ordinary bilinear
ellipse fits use direct harmonic fitting without clipping or filling masked
angular gaps; mask contaminants explicitly for these fits.

ap_isofit_superellipse (bool, default False)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`

**Description**

If True, AutoProf will fit superellipses instead of regular
ellipses. A superellipse is typically used to represent
boxy/disky isophotes. The variable controlling the transition
from a rectangle to an ellipse to a four-armed-star like shape
is C. A value of C = 2 represents an ellipse and is the starting
point of the optimization.

ap_isoinit_R_set (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Initialize.Isophote_Initialize`
- :func:`~autoprof.pipeline_steps.Isophote_Initialize.Isophote_Initialize_Sparse`

**Description**

User set initial semi-major axis length, will override the calculation.
For sparse initialization, this requests the exact outermost anchor and overrides
``ap_isoinit_limit``. If unusable, the last successful inner anchor is used with
a warning; initialization fails if no anchors are usable.
This does not enlarge the inner aperture used for the initial flux moments.

ap_isoinit_limit (float, default 3)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Initialize.Isophote_Initialize_Sparse`

**Description**

Stop sparse initialization when the median sky-subtracted intensity along
the fitted ellipse falls below this many background RMS. Must be positive.
The previous anchor seeds each fit. Crossings within a radius factor sqrt(2)
retain that anchor; otherwise the crossing is refined.
The flux-moment guess uses a separate three-RMS circular brightness check,
searching inward from approximately six PSF FWHM, with an outward fallback
for an unusable inner region.
Independent of ``ap_fit_limit``; the legacy default initializer still uses that value plus one.

ap_isoinit_ellip_set (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Initialize.Isophote_Initialize`

**Description**

User set initial ellipticity (1 - b/a), will override the calculation.
For sparse initialization, this changes only the first anchor's starting guess.
Clipped to [0, ap_iso_ellip_max]; see *ap_iso_ellip_max* for the common bound used
throughout native fitting and fitted-profile interpolation.

ap_isoinit_interpolate_method (string, default 'bilinear')
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Initialize.Isophote_Initialize`
- :func:`~autoprof.pipeline_steps.Isophote_Initialize.Isophote_Initialize_mean`

**Description**

Select method for flux interpolation while initializing
isophotes. Options are 'lanczos', 'bicubic', and 'bilinear'.
Sparse initialization requires 'bilinear'; the legacy and mean methods support all three.

ap_isoinit_pa_set (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Initialize.Isophote_Initialize`

**Description**

User set initial position angle in degrees, will override the calculation.
For sparse initialization, this changes only the first anchor's starting guess.

ap_mask_file (string, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Mask.Mask_Segmentation_Map`

**Description**

path to fits file which is a mask for the image. Must have the same dimensions as the main image.

ap_name (string, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Slice_Profiles.Slice_Profile`

**Description**

Name of the current galaxy, used for making filenames.

ap_plot_sbprof_set_errscale (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Photutils`

**Description**

Float value by which to scale errorbars on the SB profile
this makes them more visible in cases where the statistical
errors are very small.

ap_plot_sbprof_xlim (tuple, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Photutils`

**Description**

Tuple with axes limits for the x-axis in the SB profile
diagnostic plot.

ap_plot_sbprof_ylim (tuple, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Photutils`

**Description**

Tuple with axes limits for the y-axis in the SB profile
diagnostic plot. Be careful when using intensity units
since this will change the ideal axis limits.

ap_psf_deconvolution_iterations (int, default 50)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.PSF.PSF_deconvolve`

**Description**

number of itterations of the Richardson-Lucy deconvolution
algorithm to perform.

ap_psf_file (string, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.PSF.PSF_deconvolve`

**Description**

Optional argument. Path to PSF fits file. For best results the
image should have an odd number of pixels with the PSF centered
in the image.

ap_radialprofiles_expwidth (bool, default False)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Radial_Profiles.Radial_Profiles`

**Description**

Tell AutoProf to use exponentially increasing widths for radial
samples. In this case *ap_radialprofiles_width* corresponds to
the final width of the radial sampling.

ap_radialprofiles_nwedges (int, default 4)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Radial_Profiles.Radial_Profiles`

**Description**

number of radial wedges to sample. Recommended choosing a power
of 2.

ap_radialprofiles_pa (float, default 0)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Radial_Profiles.Radial_Profiles`

**Description**

user set position angle at which to measure radial wedges
relative to the global position angle, in degrees.

ap_radialprofiles_variable_pa (bool, default False)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Radial_Profiles.Radial_Profiles`

**Description**

Tell AutoProf to rotate radial sampling wedges with the position
angle profile of the galaxy.

ap_radialprofiles_width (float, default 15)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Radial_Profiles.Radial_Profiles`

**Description**

User set width of radial sampling wedges in degrees.

ap_regularize_scale (float, default 4 for harmonic fitting, 1 otherwise)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`
- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_mean`

**Description**

Scale of the shape regularization between neighbouring fitted ellipses.
For q = b/a and PA in radians, define z = -ln(q) exp(2j PA). The ellipse
penalty is abs(z_i - z_j), divided by the separation in fit-radius indices.
It is symmetric and invariant under a common rotation. A circular isophote
has z=0, so its PA does not contribute to the penalty.

Ordinary bilinear ellipse fits minimize Q2 + scale * penalty, with default 4.
Q2 is the covariance-normalized second harmonic in polar angle, using the fitted
ring or optional band for sampling and coverage. Shared bilinear pixels are accounted for; there
is no gradient-significance gate. Other interpolation methods,
custom loss modes, superellipse/Fourier shapes, and the mean fitter retain
their multiplicative objective and default 1. Previously tuned strengths may
need adjustment. Larger values favour smoother shapes. Acceptance uses the
updated radius's local loss; the first four passes omit regularization.

ap_sampleendR (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :meth:`~autoprof.Pipeline.Isophote_Pipeline.Process_Image`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`
- :func:`~autoprof.pipeline_steps.Background.Background_Mode`
- :func:`~autoprof.pipeline_steps.Mask.Mask_Segmentation_Map`

**Description**

Maximum sampling radius in pixels for normal and forced extraction.
Overrides *ap_extractfull* and the default extraction extent.
When set, all pipeline steps use a square cutout extending twice this radius
from the supplied/forced center (or image center), clipped at image edges.
Background statistics use the whole cutout, respecting masks. Input masks
and RMS maps must match the original image. Reported centers and saved masks
remain in the original image frame; pixels outside the cutout are masked.

ap_samplegeometricscale (float, default ap_scale)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`

**Description**

Growth scale for geometric sampling of the final profile. Unless explicitly
set, inherits ``ap_scale`` (normally 0.2).
When equal to ``ap_scale``, reuse the complete candidate fitting grid, including
inactive radii, then extend outward. An explicit ``ap_sampleinitR`` off this grid
retains its own grid. Geometry is copied at fitted radii; between them, interpolate
``-ln(b/a) exp(2j PA)`` linearly in log radius. Hold endpoint geometry outside
the fitted range. Integer ``geometry_source`` codes are:

- 0: fitted geometry.
- 1: interpolated geometry at an extraction resampling radius.
- 2: held endpoint geometry at an extraction resampling radius.
- 3: inactive fitting-grid radius, interpolated geometry.
- 4: inactive fitting-grid radius, held endpoint geometry.
- 5: central intensity measurement; geometry is undefined.

Endpoint-held geometry (codes 2 and 4) has NaN ellipticity and PA errors.
These describe geometry provenance, not optimizer convergence. The default
extraction limit includes the full candidate grid; an explicit
``ap_sampleendR`` still takes precedence.

ap_sampleinitR (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`

**Description**

Starting radius (in pixels) for extraction. By default (or when zero), add
an R=0 bilinear intensity measurement with NaN geometry and harmonic terms.
A positive value sets the starting radius and excludes this central row.
Extend a reused fitting grid inward at the same geometric step while radii
exceed 0.5 pixel, holding the innermost fitted geometry. Existing grid radii
are retained; new grids start at 0.5 pixel.

The central intensity error propagates the supplied total RMS map, or background
noise plus optional gain-based source noise. Masked/invalid interpolation support
leaves the measurement unavailable. Enclosed flux at R=0 is zero (magnitude
undefined). The added positive inner radii contribute to the cumulative flux;
the R=0 point itself is excluded from that integration.

ap_samplelinearscale (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`

**Description**

growth scale (in pixels) for isophotes when sampling for the
final output profile. Used when sampling linearly. Default is 1
PSF length.

ap_samplestyle (string, default 'geometric')
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`
- :func:`~autoprof.pipeline_steps.Axial_Profiles.Axial_Profiles`

**Description**

indicate if isophote sampling radii should grow linearly or
geometrically. Can also do geometric sampling at the center and
linear sampling once geometric step size equals linear. Options
are: 'linear', 'geometric', 'geometric-linear'

ap_saveto (string, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Slice_Profiles.Slice_Profile`

**Description**

Directory in which to save profile

ap_scale (float, default 0.2)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FixedPhase`
- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_Robust`
- :func:`~autoprof.pipeline_steps.Isophote_Fit.Isophote_Fit_FFT_mean`

**Description**

growth scale when fitting isophotes, not the same as
*ap_sample---scale*.

ap_set_background (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Background.Background_Mode`
- :func:`~autoprof.pipeline_steps.Background.Background_DilatedSources`
- :func:`~autoprof.pipeline_steps.Background.Background_Basic`

**Description**

User provided background value in flux

ap_set_background_noise (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Background.Background_Mode`
- :func:`~autoprof.pipeline_steps.Background.Background_DilatedSources`
- :func:`~autoprof.pipeline_steps.Background.Background_Basic`

**Description**

User provided background noise level in flux

ap_set_center (dict, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Plotting_Steps.Plot_Galaxy_Image`
- :func:`~autoprof.pipeline_steps.Center.Center_Forced`
- :func:`~autoprof.pipeline_steps.Center.Center_2DGaussian`
- :func:`~autoprof.pipeline_steps.Center.Center_1DGaussian`
- :func:`~autoprof.pipeline_steps.Center.Center_OfMass`
- :func:`~autoprof.pipeline_steps.Center.Center_HillClimb`
- :func:`~autoprof.pipeline_steps.Center.Center_HillClimb_mean`

**Description**

user provided fixed center for rest of calculations. Center
should be formatted as:

.. code-block:: python

  {'x':float, 'y': float}

, where the floats are the center coordinates in pixels. If not
given, Autoprof will default to a guess of the image center.

ap_set_psf (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.PSF.PSF_IRAF`
- :func:`~autoprof.pipeline_steps.PSF.PSF_StarFind`
- :func:`~autoprof.pipeline_steps.PSF.PSF_Image`

**Description**

force AutoProf to use this PSF value (in pixels) instead of
calculating its own.

ap_slice_anchor (dict, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Slice_Profiles.Slice_Profile`

**Description**

Coordinates for the starting point of the slice as a dictionary
formatted "{'x': x-coord, 'y': y-coord}" in pixel units.

ap_slice_length (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Slice_Profiles.Slice_Profile`

**Description**

Length of the slice from anchor point in pixel units. By
default, use init ellipse semi-major axis length

ap_slice_pa (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Slice_Profiles.Slice_Profile`

**Description**

Position angle of the slice in degrees, counter-clockwise
relative to the x-axis.

ap_slice_step (float, default None)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Slice_Profiles.Slice_Profile`

**Description**

Distance between samples for the profile along the
slice. By default use the PSF.

ap_slice_width (float, default 10)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Slice_Profiles.Slice_Profile`

**Description**

Width of the slice in pixel units.

ap_truncate_evaluation (bool, default False)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`

**Description**

Stop evaluating new isophotes once two negative flux isophotes
have been recorded, presumed to have reached the end of the
profile.

ap_zeropoint (float, default 22.5)
----------------------------------------------------------------------

**Referencing Methods**

- :func:`~autoprof.pipeline_steps.Slice_Profiles.Slice_Profile`
- :func:`~autoprof.pipeline_steps.Ellipse_Model.EllipseModel`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Forced`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract`
- :func:`~autoprof.pipeline_steps.Isophote_Extract.Isophote_Extract_Photutils`
- :func:`~autoprof.pipeline_steps.Axial_Profiles.Axial_Profiles`

**Description**

Photometric zero point. For converting flux to mag units.
