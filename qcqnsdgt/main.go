package main

import (
	"flag"
	"fmt"
	"math"
	"math/cmplx"
	"os"
	"slices"

	"github.com/neputevshina/nanowarp-lab/common"
	"github.com/neputevshina/nanowarp-lab/common/window"
	"github.com/neputevshina/pffft"
	"gonum.org/v1/gonum/floats"
)

var ffile = flag.String("i", "", "input WAV `path`")
var foffset = flag.Int("off", 0, "sample `offset` in file at which transform is calculated")
var ff0 = flag.Float64("f0", 22.05, "fundamental frequency of the transform in `hz`")
var fnfft = flag.Int("nfft", 16384, "nfft in `samples`")
var freso = flag.Int("v", 96, "vertical resolution in bins per octave")
var fq = flag.Float64("q", 10, "bandwidth in multiples of q")
var fmode = flag.String("mode", `log`, "type of output: “linear”, “log”, “phase”, “cif”, “lgd” or “windows”")

func main() {
	flag.Parse()

	if *ffile == `` {
		flag.Usage()
		os.Exit(1)
	}
	wav := common.INeedAWav(*ffile)

	F0 := *ff0
	fs := float64(wav.Properties().Samplerate)
	nfft := *fnfft
	reso := float64(*freso) // Frequency bins per octave
	// I FUCKING HATE GO
	Q := 1. / (math.Pow(2, 1./reso) - math.Pow(2, -1./reso))

	nocts := math.Log2(fs) - math.Log2(F0)
	height := int(nocts * reso)

	f := F0 * math.Pow(2, float64(height-1)/reso)
	maxbw := *fq * f / Q
	width := int(math.Pow(2, math.Ceil(math.Log2(maxbw*float64(nfft)/fs))))

	bibuf := make2[float64](wav.Properties().Nch, nfft)
	buf := make([]float64, nfft)
	buf2 := make([]float64, nfft)
	X := make([]complex128, nfft/2+1)
	Xd := make([]complex128, nfft/2+1)
	Y := make([]complex128, nfft/2+1)
	Yd := make([]complex128, nfft/2+1)
	Z := make([]complex128, width)
	B := make([]complex128, width)
	Zd := make([]complex128, width)
	win := slices.Clone(buf)
	window.Hann(win)
	dx := window.Dx(win)

	fft := pffft.NewFFT(nfft)
	fft2 := pffft.NewComplexFFT(width)

	err := wav.GrainSeek(nil, int64(*foffset), bibuf)
	if err != nil {
		panic(err)
	}
	for ch := range bibuf {
		floats.Add(buf, bibuf[ch])
		floats.Add(buf2, bibuf[ch])
	}
	// floats.Mul(buf, win)
	floats.Mul(buf2, dx)
	fft.Coefficients(X, buf)
	fft.Coefficients(Xd, buf2)

	// Now for the fun part!
	frame := make2[float64](height, width)
	frame2 := make([]float64, nfft)
	imode := 0
	switch *fmode {
	case `log`:
		imode = 0
	case `linear`:
		imode = 1
	case `phase`:
		imode = 2
	case `cif`:
		imode = 3
	case `lgd`:
		imode = 4
	case `windows`:
		imode = 5
	default:
		fmt.Fprintln(os.Stderr, `unknown mode “`, *fmode, `”`)
		flag.Usage()
		os.Exit(1)
	}
	for i := range height {
		f := F0 * math.Pow(2, float64(i-1)/reso)
		bw := *fq * f / Q
		if i == 0 {
			f, bw = 0, 2*F0
		}
		sc := float64(nfft) / fs / 2

		if imode == 5 {
			bandpasshann2(frame[i], (f-bw)*sc, (f+bw)*sc)
			continue
		}

		copy(Y, X)
		copy(Yd, Xd)
		bandpasshann(Y, (f-bw)*sc, (f+bw)*sc)
		// bandpasshann2(frame2, (f-bw)*sc, (f+bw)*sc)
		// println((f-bw)*sc, (f+bw)*sc, (f+bw)*sc-(f-bw)*sc)
		// waveform.Dump(frame2)
		_ = frame2

		j := clamp(0, width, int((f-bw)*sc))
		clear(B)
		copy(B, Y[j:j+width])
		fft2.Sequence(Z, B)
		if imode == 3 {
			clear(B)
			copy(B, Y[j:j+width])
			fft2.Sequence(Zd, B)
		}
		for s := range frame[i] {
			switch imode {
			case 0:
				frame[i][s] = math.Log1p(cmplx.Abs(Z[s]))
			case 1:
				frame[i][s] = cmplx.Abs(Z[s])
			case 2:
				frame[i][s] = cmplx.Phase(Z[s])
			case 3:
				if cmplx.Abs(Z[s]) > 0 {
					// println(imag(Zd[s]/Z[s]) / math.Pi)
					frame[i][clamp(0, width-1, s+int(imag(Zd[s]/Z[s])/math.Pi))] += math.Log1p(cmplx.Abs(Z[s]))
				}
			case 4:
				panic(`unimplemented`)
			}
		}
	}
	dumpTexture(nil, frame, `asdf.png`)
}

func bandpasshann(out []complex128, from, to float64) {
	for i := range out {
		x := unmix(from, to, clamp(from, to, float64(i)))
		out[i] *= complex(0.5*(1-math.Cos(2*math.Pi*x)), 0)
	}
}

func bandpasshann2(out []float64, from, to float64) {
	for i := range out {
		x := unmix(from, to, clamp(from, to, float64(i)))
		out[i] = 0.5 * (1 - math.Cos(2*math.Pi*x))
	}
}

func bandpasshanncif(out []complex128, from, to float64) {
	for i := range out {
		x := unmix(from, to, clamp(from, to, float64(i)))
		out[i] *= complex(-math.Pi*math.Sin(2*math.Pi*(x-0.5)), 0)
	}
}
