$ErrorActionPreference = 'Stop'
$existing = Join-Path $PSScriptRoot 'fresnel-simulator.ps1'
# Load the validated radial Gaussian solver for an independent cross-check.
if (-not ('MidirFresnel' -as [type])) { & $existing | Out-Null }

if (-not ('MidirFresnel2D' -as [type])) {
Add-Type -TypeDefinition @"
using System;
using System.Text;
using System.Globalization;

public static class MidirFresnel2D
{
    const double Lambda = 4e-6, A = .075, W = .05, Core = .02;
    static readonly string[] Names = { "Gaussian", "LG (p=0, l=1)", "HG (m=1, n=0)", "Airy (2D)", "Top-hat" };

    sealed class Pupil
    {
        public readonly int N;
        public readonly double Dx;
        public readonly double[] X, Real, Imag;
        public Pupil(int beam, int n)
        {
            N = n;
            Dx = 2 * A / n;
            X = new double[n];
            Real = new double[n*n];
            Imag = new double[n*n];
            double[] airy = new double[n];
            for (int i = 0; i < n; i++) {
                X[i] = (i + .5) * Dx - A;
                airy[i] = Airy(X[i] / .018 - .90);
            }
            double power = 0;
            for (int j = 0; j < n; j++) for (int i = 0; i < n; i++) {
                double x = X[i], y = X[j];
                double coverage = DiskCoverage(x, y, Dx, A);
                if (coverage == 0) continue;
                double g = Math.Exp(-(x*x + y*y)/(W*W));
                double r = g, im = 0;
                if (beam == 1) { r = x/W*g; im = y/W*g; }
                if (beam == 2) r = x/W*g;
                if (beam == 3) r = airy[i]*airy[j];
                if (beam == 4) r = 1;
                int k = j*n+i;
                Real[k] = coverage*r;
                Imag[k] = coverage*im;
                power += coverage*(r*r+im*im)*Dx*Dx;
            }
            double factor = 1/Math.Sqrt(power);
            for (int k = 0; k < Real.Length; k++) {
                Real[k] *= factor;
                Imag[k] *= factor;
            }
        }
    }

    static double Airy(double x)
    {
        // Ai solves y''=x*y. Taylor coefficients obey a[k]=a[k-3]/(k*(k-1)).
        double value = 0, power = 1;
        double[] coefficients = new double[75];
        coefficients[0] = .3550280538878172;
        coefficients[1] = -.2588194037928068;
        for (int k = 0; k < coefficients.Length; k++) {
            if (k >= 3) coefficients[k] = coefficients[k-3]/(k*(k-1));
            value += coefficients[k]*power;
            power *= x;
        }
        return value * Math.Exp(.12*x);
    }

    static double DiskCoverage(double x, double y, double step, double radius)
    {
        double r = Math.Sqrt(x*x+y*y), margin = step/Math.Sqrt(2);
        if (r < radius-margin) return 1;
        if (r > radius+margin) return 0;
        int count = 0;
        for (int j = 0; j < 8; j++) for (int i = 0; i < 8; i++) {
            double u = x+step*((i+.5)/8-.5), v = y+step*((j+.5)/8-.5);
            if (u*u+v*v <= radius*radius) count++;
        }
        return count/64.0;
    }

    // Two successive one-dimensional sums evaluate the 2D Fresnel integral.
    // The input chirp is split between the two sums. The output chirp has unit magnitude.
    static double[] Image(Pupil pupil, double z, double start, double step, int m)
    {
        int n = pupil.N;
        double phaseScale = Math.PI/(Lambda*z);
        double[] c = new double[m*n], s = new double[m*n];
        for (int u = 0; u < m; u++) for (int i = 0; i < n; i++) {
            double x = pupil.X[i], rx = start+step*u;
            double phase = phaseScale*(x*x-2*rx*x);
            c[u*n+i] = Math.Cos(phase);
            s[u*n+i] = Math.Sin(phase);
        }
        double[] tr = new double[m*n], ti = new double[m*n];
        for (int u = 0; u < m; u++) for (int j = 0; j < n; j++) {
            double re = 0, im = 0;
            for (int i = 0; i < n; i++) {
                int k = j*n+i, f = u*n+i;
                re += c[f]*pupil.Real[k]-s[f]*pupil.Imag[k];
                im += c[f]*pupil.Imag[k]+s[f]*pupil.Real[k];
            }
            tr[u*n+j] = re;
            ti[u*n+j] = im;
        }
        double scale = Math.Pow(pupil.Dx*pupil.Dx/(Lambda*z),2);
        double[] image = new double[m*m];
        for (int v = 0; v < m; v++) for (int u = 0; u < m; u++) {
            double re = 0, im = 0;
            for (int j = 0; j < n; j++) {
                int f = v*n+j, k = u*n+j;
                re += c[f]*tr[k]-s[f]*ti[k];
                im += c[f]*ti[k]+s[f]*tr[k];
            }
            image[v*m+u] = scale*(re*re+im*im);
        }
        return image;
    }

    static double Width(double[] image, int index, int stride, int position, int size, double step, double threshold)
    {
        double[] edges = new double[2];
        for (int side = 0; side < 2; side++) {
            int direction = side == 0 ? -1 : 1, offset = direction;
            while (position+offset >= 0 && position+offset < size && image[index+offset*stride] > threshold)
                offset += direction;
            if (position+offset < 0 || position+offset >= size) return double.NaN;
            double outside = image[index+offset*stride], inside = image[index+(offset-direction)*stride];
            edges[side] = Math.Abs(offset)-1+(inside-threshold)/(inside-outside);
        }
        return (edges[0]+edges[1])*step;
    }

    static double[] Measure(Pupil pupil, double z, int imageSize, int coreSize, int expansion = 1)
    {
        double half = expansion*(A+2.5*Lambda*z/(2*A));
        double step = 2*half/(imageSize-1);
        double[] image = Image(pupil,z,-half,step,imageSize);
        int peak = 0;
        for (int i = 1; i < image.Length; i++) {
            if (image[i] > image[peak]*(1+1e-11)) peak = i;
        }
        int x = peak%imageSize, y = peak/imageSize;
        if (x < 2 || y < 2 || x >= imageSize-2 || y >= imageSize-2)
            return Retry(pupil,z,imageSize,coreSize,expansion);
        double peakRadius = Math.Sqrt(Math.Pow(x*step-half,2)+Math.Pow(y*step-half,2));
        double coreStep = 2*Core/coreSize;
        double[] core = Image(pupil,z,-Core+coreStep/2,coreStep,coreSize);
        double corePower = 0;
        for (int j = 0; j < coreSize; j++) for (int i = 0; i < coreSize; i++)
            corePower += core[j*coreSize+i]*DiskCoverage((i+.5)*coreStep-Core,(j+.5)*coreStep-Core,coreStep,Core);
        double halfPeak = image[peak]*.5, oneOverE2 = image[peak]*Math.Exp(-2);
        var result = new[] { corePower*coreStep*coreStep,
            Width(image,peak,1,x,imageSize,step,halfPeak),
            Width(image,peak,imageSize,y,imageSize,step,halfPeak),
            Width(image,peak,1,x,imageSize,step,oneOverE2)/2,
            Width(image,peak,imageSize,y,imageSize,step,oneOverE2)/2,
            peakRadius };
        foreach (double value in result)
            if (double.IsNaN(value) || double.IsInfinity(value))
                return Retry(pupil,z,imageSize,coreSize,expansion);
        return result;
    }

    static double[] Retry(Pupil pupil, double z, int imageSize, int coreSize, int expansion)
    {
        if (expansion >= 2) throw new InvalidOperationException("Could not resolve a width at " + z + " m.");
        return Measure(pupil,z,2*imageSize-1,coreSize,2);
    }

    public static string Run(double[][] radialReference)
    {
        var report = new StringBuilder();
        report.AppendLine("# Step 5: 2D Fresnel comparison");
        report.AppendLine();
        report.AppendLine("All runs use 4 µm, a 15 cm diameter circular pupil, equal launched power after clipping, and aligned free-space propagation at 1–10 km. The receiver is a fixed, on-axis disk of radius 2 cm. Launch profiles are representative examples without optimization or modeled shaping losses.");
        report.AppendLine();
        report.AppendLine("- Gaussian, LG(p=0, l=+1), and HG(m=1, n=0) use the same 5 cm Gaussian envelope radius. LG includes its vortex phase and HG includes its sign change.");
        report.AppendLine("- The finite-energy Airy field is Ai(sx) Ai(sy) exp[0.12(sx+sy)], with s = coordinate/1.8 cm − 0.90, so the launch main lobe is approximately centered.");
        report.AppendLine("- The circular top-hat has uniform amplitude and phase inside the pupil.");
        report.AppendLine();
        report.AppendLine("FWHM and the 1/e² half-widths are x/y cuts through a brightest sampled point and use the first threshold crossing on each side. For a ring or multiple lobes these describe local cuts, and some cuts can span multiple lobes. Peak offset is the distance from that point to the fixed receiver axis. The receiver disk does not follow the peak.");
        report.AppendLine();
        report.AppendLine("| Beam | Distance (km) | FWHM x / y (cm) | 1/e² half-width x / y (cm) | Peak offset (cm) | Power in fixed core (%) |");
        report.AppendLine("| --- | ---: | ---: | ---: | ---: | ---: |");
        double gaussianCoreError = 0, gaussianWidthError = 0, coreChange = 0, peakChange = 0, axisNullRatio = 0;

        for (int beam = 0; beam < 5; beam++) {
            var coarse = new Pupil(beam,112);
            var fine = new Pupil(beam,224);
            for (int km = 1; km <= 10; km++) {
                double z = 1000*km;
                double[] r = Measure(fine,z,281,80);
                double[] check = Measure(coarse,z,181,48);
                foreach (double value in r) if (double.IsNaN(value) || double.IsInfinity(value))
                    throw new InvalidOperationException("Invalid measurement or observation window too small.");
                if (r[0] < 0 || r[0] > 1) throw new InvalidOperationException("Unphysical core power fraction.");
                coreChange = Math.Max(coreChange,Math.Abs(r[0]-check[0]));
                peakChange = Math.Max(peakChange,Math.Abs(r[5]-check[5]));
                if (beam == 0) {
                    double[] reference = radialReference[km-1];
                    gaussianCoreError = Math.Max(gaussianCoreError,Math.Abs(r[0]-reference[1]));
                    gaussianWidthError = Math.Max(gaussianWidthError,Math.Abs(r[1]-reference[0])/reference[0]);
                    gaussianWidthError = Math.Max(gaussianWidthError,Math.Abs(r[3]-reference[3])/reference[3]);
                }
                if (beam == 1 || beam == 2) {
                    double axis = Image(fine,z,0,0,1)[0];
                    axisNullRatio = Math.Max(axisNullRatio,axis*Math.Pow(Lambda*z/(2*A),2));
                }

                report.AppendFormat(CultureInfo.InvariantCulture,"| {0} | {1} | {2:F2} / {3:F2} | {4:F2} / {5:F2} | {6:F2} | {7:F3} |\n",
                    Names[beam],km,100*r[1],100*r[2],100*r[3],100*r[4],100*r[5],100*r[0]);
            }
        }
        bool pass = gaussianCoreError < .0003 && gaussianWidthError < .006 && coreChange < .0008 && axisNullRatio < 1e-15;
        report.AppendLine();
        report.AppendLine("## Numerical checks");
        report.AppendLine();
        report.AppendFormat(CultureInfo.InvariantCulture,"- Against the independent radial Gaussian model, maximum core-power difference {0:F4} percentage points and maximum x-width relative error {1:F3}%.\n",100*gaussianCoreError,100*gaussianWidthError);
        report.AppendFormat(CultureInfo.InvariantCulture,"- Refining the launch grid from 112² to 224², the image grid from 181² to 281², and the core grid from 48² to 80² changed core power by at most {0:F4} percentage points and sampled peak offset by at most {1:F2} cm. Local width cuts and peak offsets can vary with the sampling of tied maxima.\n",100*coreChange,100*peakChange);
        report.AppendFormat(CultureInfo.InvariantCulture,"- LG and HG retained the expected on-axis null. Validation status: {0}.\n", pass?"PASS":"FAIL");
        report.AppendLine();
        report.AppendLine("Run again with `pwsh -NoProfile -File ./fresnel-beam-comparison.ps1` from this folder.");
        report.AppendLine();
        report.AppendLine("Airy launch reference: [Siviloglou and Christodoulides, Optics Letters 32, 979–981](https://opg.optica.org/ol/abstract.cfm?uri=ol-32-8-979).");
        if (!pass) throw new InvalidOperationException(report.ToString());
        return report.ToString();
    }
}
"@ -CompilerOptions "/optimize+"
}
$reference = [double[][]]::new(10)
foreach ($km in 1..10) {
    $reference[$km-1] = [MidirFresnel]::Measure(1000*$km, 0.075, 1024, 256)
}
$report = [MidirFresnel2D]::Run($reference)
$report | Set-Content -LiteralPath (Join-Path $PSScriptRoot 'step-05-beam-comparison.md') -Encoding utf8
$report
