package main

import (
	"flag"
	"math"
	"os"
	"slices"

	"github.com/neputevshina/nanowarp-lab/common/window"
	"github.com/neputevshina/nanowarp/dspio/wavio"
	"gonum.org/v1/gonum/cmplxs"
	"gonum.org/v1/gonum/dsp/fourier"
	"gonum.org/v1/gonum/floats"
)

var ffile = flag.String("i", "", "input WAV `path`")
var foffset = flag.Int("off", 0, "`offset` at which transform is calculated")

func main() {
	flag.Parse()

	const nfft = 4096
	const fs = 44100
	const reso = 96      // Frequency bins per octave
	const F0 = fs / nfft // Fundamental of nfft-sized grain

	nocts := math.Log2(nfft) // Number of octaves between F0 and Fs.
	height := int(nocts * reso)
	width := nfft // /2 + 1 // aka nbins

	// I FUCKING HATE GO
	Q := 1. / (math.Pow(2, 1./reso) - math.Pow(2, -1./reso))

	if *ffile == `` {
		flag.Usage()
		os.Exit(1)
	}
	file, err := os.Open(*ffile)
	if err != nil {
		panic(err)
	}
	wav, err := wavio.NewDecoder(file)

	bibuf := make2[float64](wav.Properties().Nch, nfft)
	buf := make([]float64, nfft)
	cbuf := make([]complex128, nfft)
	X := make([]complex128, width)
	Y := make([]complex128, width)
	Z := make([]complex128, width)
	win := slices.Clone(buf)
	window.Hann(win)
	fft := fourier.NewCmplxFFT(nfft)

	err = wav.GrainSeek(err, int64(*foffset), bibuf)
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
	for i := range height {
		copy(Y, X)
		f := F0 * math.Pow(2, float64(i-1)/reso)
		bw := 10 * f / Q
		if i == 0 {
			f, bw = 0, 2*F0
		}
		bandpasshann(Y, (f-bw)/fs*nfft, (f+bw)/fs*nfft)
		fft.Sequence(Z, Y)
		cmplxs.Abs(frame[i], Z)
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
