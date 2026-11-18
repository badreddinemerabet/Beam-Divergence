param()

$ErrorActionPreference = 'Stop'
$culture = [System.Globalization.CultureInfo]::InvariantCulture

if (-not ('MidirFresnel' -as [type])) {
    Add-Type -TypeDefinition @"
using System;

public sealed class MidirFresnel
{
    public const double Wavelength = 4e-6;
    public const double WaistRadius = 0.05;
    public const double CoreRadius = 0.02;

    // Scalar Fresnel diffraction for a circularly symmetric pupil.
    // The common output phase cancels when calculating intensity.
    public static double Intensity(double z, double rho, double pupilRadius, int steps)
    {
        double spacing = pupilRadius / steps;
        double fresnelScale = Math.PI / (Wavelength * z);
        double real = 0.0;
        double imaginary = 0.0;
        for (int i = 1; i <= steps; i++)
        {
            double r = i * spacing;
            double weight = i == steps ? 1 : (i % 2 == 0 ? 2 : 4);
            double phase = fresnelScale * r * r;
            double amplitude = Math.Exp(-r * r / (WaistRadius * WaistRadius));
            double term = weight * amplitude * BesselJ0(2 * fresnelScale * rho * r) * r;
            real += term * Math.Cos(phase);
            imaginary += term * Math.Sin(phase);
        }
        double scale = 2 * fresnelScale * spacing / 3;
        return scale * scale * (real * real + imaginary * imaginary);
    }

    private static double RadiusAtIntensity(double z, double pupilRadius, int steps, double fraction)
    {
        double threshold = Intensity(z, 0, pupilRadius, steps) * fraction;
        double increment = Math.Min(WaistRadius, Wavelength * z / (2 * pupilRadius)) / 16;
        double lower = 0;
        double upper = increment;
        while (Intensity(z, upper, pupilRadius, steps) > threshold)
        {
            lower = upper;
            upper += increment;
            if (upper > 10) throw new InvalidOperationException("No central intensity crossing found.");
        }
        for (int i = 0; i < 34; i++)
        {
            double midpoint = (lower + upper) / 2;
            if (Intensity(z, midpoint, pupilRadius, steps) > threshold) lower = midpoint;
            else upper = midpoint;
        }

        return (lower + upper) / 2;
    }

    public static double[] Measure(double z, double pupilRadius, int steps, int coreSteps)
    {
        double fwhm = 2 * RadiusAtIntensity(z, pupilRadius, steps, 0.5);
        double arrivalRadius = RadiusAtIntensity(z, pupilRadius, steps, Math.Exp(-2));
        double spacing = CoreRadius / coreSteps;
        double integral = 0;
        for (int i = 1; i <= coreSteps; i++)
        {
            double rho = i * spacing;
            double weight = i == coreSteps ? 1 : (i % 2 == 0 ? 2 : 4);
            integral += weight * rho * Intensity(z, rho, pupilRadius, steps);
        }
        double corePower = 2 * Math.PI * spacing / 3 * integral;
        double sourcePower = Math.PI * WaistRadius * WaistRadius / 2;
        double launchedFraction = 1 - Math.Exp(-2 * pupilRadius * pupilRadius / (WaistRadius * WaistRadius));
        return new[] {fwhm, corePower / (sourcePower * launchedFraction), launchedFraction, arrivalRadius};
    }

    public static double[] Gaussian(double z)
    {
        double rayleighRange = Math.PI * WaistRadius * WaistRadius / Wavelength;
        double radius = WaistRadius * Math.Sqrt(1 + Math.Pow(z / rayleighRange, 2));
        return new[] {Math.Sqrt(2 * Math.Log(2)) * radius,
                      1 - Math.Exp(-2 * Math.Pow(CoreRadius / radius, 2)), radius};
    }

    public static double CheckBessel()
    {
        // Independent angular-integral reference for the Bessel kernel.
        double maximum = 0;
        for (int i = 0; i <= 256; i++)
        {
            double x = i / 8.0;
            double reference = 0;
            for (int j = 0; j < 256; j++)
                reference += Math.Cos(x * Math.Cos(2 * Math.PI * j / 256));
            maximum = Math.Max(maximum, Math.Abs(BesselJ0(x) - reference / 256));
        }
        return maximum;
    }

    private static double BesselJ0(double x)
    {
        if (x <= 12)
        {
            double term = 1;
            double sum = term;
            for (int m = 1; m <= 60; m++)
            {
                term *= -x * x / (4.0 * m * m);
                sum += term;
                if (Math.Abs(term) < 1e-17) break;
            }
            return sum;
        }

        // Large-argument expansion avoids cancellation in the power series.
        double coefficient = 1;
        double even = 1;
        double odd = 0;
        for (int m = 1; m <= 12; m++)
        {
            coefficient *= -Math.Pow(2 * m - 1, 2) / (8 * m * x);
            if (m % 2 == 0) even += m % 4 == 0 ? coefficient : -coefficient;
            else odd += m % 4 == 1 ? coefficient : -coefficient;
        }
        double phase = x - Math.PI / 4;
        return Math.Sqrt(2 / (Math.PI * x)) * (even * Math.Cos(phase) - odd * Math.Sin(phase));
    }
}
"@
}

$report = [System.Collections.Generic.List[string]]::new()
$report.AddRange([string[]]@(
    '# Step 4: Fresnel simulator and checks',
    '',
    'The simulator propagates a circularly symmetric Gaussian with a flat launch wavefront at 4 µm. It uses the radial Fresnel integral, including the zero-order Bessel kernel, and composite Simpson quadrature. FWHM is the diameter of the first half-maximum crossing of the central spot. Arrival radius is the distance from the axis to the first point where intensity falls to 1/e² (13.5%) of its on-axis value. Core power is integrated within a radius of 2 cm.',
    '',
    'The launch waist radius is 5 cm in both cases. A 60 cm numerical pupil diameter captures effectively all of the Gaussian and is used for the analytical check. The illustrative 15 cm hard aperture clips 1.11% of the incident power. Its core-power column is normalized to power after the aperture. The final column uses power before the aperture.',
    '',
    '| Distance (km) | Gaussian formula FWHM (cm) | Fresnel FWHM (cm) | Gaussian formula core (%) | Fresnel core (%) | 15 cm aperture FWHM (cm) | 15 cm aperture core, launched (%) | 15 cm aperture core, incident (%) | Gaussian formula arrival radius (cm) | Fresnel arrival radius (cm) | 15 cm aperture arrival radius (cm) |',
    '| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |'
))
$widthError = $powerError = $mediumWidthChange = $mediumPowerChange = $fineWidthChange = $finePowerChange = 0.0

$arrivalError = $arrivalGridChange = 0.0
foreach ($km in 1..10) {
    $z = 1000.0 * $km
    $analytic = [MidirFresnel]::Gaussian($z)
    $reference = [MidirFresnel]::Measure($z, 0.30, 1024, 256)
    $coarse = [MidirFresnel]::Measure($z, 0.075, 256, 64)
    $medium = [MidirFresnel]::Measure($z, 0.075, 512, 128)
    $fine = [MidirFresnel]::Measure($z, 0.075, 1024, 256)
    $arrivalError = [math]::Max($arrivalError, [math]::Abs($reference[3] - $analytic[2]) / $analytic[2])
    $arrivalGridChange = [math]::Max($arrivalGridChange, [math]::Abs($medium[3] - $fine[3]) / $fine[3])
    $widthError = [math]::Max($widthError, [math]::Abs($reference[0] - $analytic[0]) / $analytic[0])
    $powerError = [math]::Max($powerError, [math]::Abs($reference[1] - $analytic[1]) / $analytic[1])
    $mediumWidthChange = [math]::Max($mediumWidthChange, [math]::Abs($coarse[0] - $medium[0]) / $medium[0])
    $mediumPowerChange = [math]::Max($mediumPowerChange, [math]::Abs($coarse[1] - $medium[1]) / $medium[1])
    $fineWidthChange = [math]::Max($fineWidthChange, [math]::Abs($medium[0] - $fine[0]) / $fine[0])
    $finePowerChange = [math]::Max($finePowerChange, [math]::Abs($medium[1] - $fine[1]) / $fine[1])
    $report.Add([string]::Format($culture, '| {0} | {1:F3} | {2:F3} | {3:F3} | {4:F3} | {5:F3} | {6:F3} | {7:F3} | {8:F3} | {9:F3} | {10:F3} |',
        [object[]]@($km, (100*$analytic[0]), (100*$reference[0]), (100*$analytic[1]), (100*$reference[1]), (100*$fine[0]), (100*$fine[1]), (100*$fine[1]*$fine[2]), (100*$analytic[2]), (100*$reference[3]), (100*$fine[3]))))
}

$besselError = [MidirFresnel]::CheckBessel()
$pass = ($arrivalError -lt 1e-5 -and $arrivalGridChange -lt 1e-5 -and $widthError -lt 1e-5 -and $powerError -lt 1e-5 -and $fineWidthChange -lt 1e-5 -and $finePowerChange -lt 1e-5 -and $besselError -lt 1e-7)
$report.Add('')
$report.Add('## Validation')
$report.Add('')
$report.Add('All reported errors are the maximum over the ten distances, except the Bessel-kernel check.')
$report.Add('')
$report.Add([string]::Format($culture, '- Arrival radius: relative error against the analytical Gaussian {0:E2}, relative change under final aperture grid refinement {1:E2}.', $arrivalError, $arrivalGridChange))
$report.Add('')
$report.Add([string]::Format($culture, '- Analytical Gaussian comparison: FWHM relative error {0:E2}, core-power relative error {1:E2}.', $widthError, $powerError))
$report.Add([string]::Format($culture, '- Aperture grid refinement, 256 to 512 pupil intervals: FWHM relative change {0:E2}, core-power relative change {1:E2}.', $mediumWidthChange, $mediumPowerChange))
$report.Add([string]::Format($culture, '- Aperture grid refinement, 512 to 1024 pupil intervals: FWHM relative change {0:E2}, core-power relative change {1:E2}. Core integration intervals also doubled at each refinement.', $fineWidthChange, $finePowerChange))
$report.Add([string]::Format($culture, '- Bessel kernel compared with independent angular quadrature: maximum absolute error {0:E2}.', $besselError))
$report.Add(('- Validation status: ' + $(if ($pass) { 'PASS' } else { 'FAIL' }) + '. The thresholds are 1e-5 relative for the analytical comparison and final grid refinement, and 1e-7 absolute for the kernel.'))
$report.Add('')
$report.Add('## Run again')
$report.Add('')
$report.Add('From this folder, run `pwsh -NoProfile -File ./fresnel-simulator.ps1`. The script updates this report. It uses PowerShell and .NET without Python dependencies.')
$report.Add('')
$report.Add('The radial model covers centered circular pupils and axisymmetric launch profiles. It can be extended to radial phase masks, Bessel–Gaussian beams, and circular Airy beams. A conventional Airy beam that bends sideways requires a two-dimensional model.')
$reportPath = Join-Path $PSScriptRoot 'step-04-fresnel-validation.md'
$report | Set-Content -LiteralPath $reportPath -Encoding utf8
Get-Content -LiteralPath $reportPath
if (-not $pass) { throw 'The numerical validation did not meet the specified thresholds.' }
