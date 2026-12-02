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
	"gonum.org/v1/gonum/dsp/fourier"
	"gonum.org/v1/gonum/floats"
)

var ffile = flag.String("i", "", "input WAV `path`")
var foffset = flag.Int("off", 0, "`offset` at which transform is calculated")
var ff0 = flag.Float64("f0", 30, "fundamental frequency of the transform in `hz`")
var fnfft = flag.Int("nfft", 16384, "nfft in `samples`")
var freso = flag.Int("v", 96, "vertical resolution in bins per octave")
var fq = flag.Float64("q", 10, "bandwidth in multiples of q")
var fmode = flag.String("mode", `log`, "type of output: “linear”, “log” or “phase”")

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
	width := nfft // /2 + 1 // aka nbins

	bibuf := make2[float64](wav.Properties().Nch, nfft)
	buf := make([]float64, nfft)
	cbuf := make([]complex128, nfft)
	X := make([]complex128, width)
	Y := make([]complex128, width)
	Z := make([]complex128, width)
	win := slices.Clone(buf)
	window.Hann(win)
	fft := fourier.NewCmplxFFT(nfft)

	err := wav.GrainSeek(nil, int64(*foffset), bibuf)
	if err != nil {
		panic(err)
	}
	for ch := range bibuf {
		floats.Add(buf, bibuf[ch])
	}
	floats.Mul(buf, win)
	for i := range buf {
		cbuf[i] = complex(buf[i], 0)
	}

	fft.Coefficients(X, cbuf)

	// Now for the fun part!
	frame := make2[float64](height, nfft)
	// frame2 := make([]float64, nfft)
	// _ = frame2
	imode := 0
	switch *fmode {
	case `log`:
		imode = 0
	case `linear`:
		imode = 1
	case `phase`:
		imode = 2
	default:
		fmt.Fprintln(os.Stderr, `unknown mode “`, *fmode, `”`)
		flag.Usage()
		os.Exit(1)
	}
	for i := range height {
		copy(Y, X)
		f := F0 * math.Pow(2, float64(i-1)/reso)
		bw := *fq * f / Q
		if i == 0 {
			f, bw = 0, 2*F0
		}
		sc := float64(nfft) / fs / 2
		bandpasshann(Y, (f-bw)*sc, (f+bw)*sc)
		fft.Sequence(Z, Y)
		for s := range frame[i] {
			switch imode {
			case 0:
				frame[i][s] = math.Log1p(cmplx.Abs(Z[s]))
			case 1:
				frame[i][s] = cmplx.Abs(Z[s])
			case 2:
				frame[i][s] = cmplx.Phase(Z[s])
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

func bandpasssinc(out []complex128, from, to float64) {
	for i := range out {
		x := unmix(from, to, clamp(from, to, float64(i)))
		xx := math.Pi * (x - 1)
		out[i] *= complex(bitsafe(math.Sin(xx)/xx), 0)
	}
}

func bandpasshann2(out []float64, from, to float64) {
	for i := range out {
		x := unmix(from, to, clamp(from, to, float64(i)))

		out[i] = 0.5 * (1 - math.Cos(2*math.Pi*x))
	}
}
