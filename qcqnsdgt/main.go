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
	"gonum.org/v1/gonum/dsp/fourier"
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

	fs := float64(wav.Properties().Samplerate)
	nfft := *fnfft
	reso := float64(*freso) // Frequency bins per octave
	// I FUCKING HATE GO
	Q := 1. / (math.Pow(2, 1./reso) - math.Pow(2, -1./reso))
	println(Q)
	F0 := *ff0

	nocts := math.Log2(fs) - math.Log2(F0)
	height := int(reso*nocts + 1)

	f := F0 * math.Pow(2, float64(height-1)/reso) / 2
	maxbw := *fq * f / Q
	width := pffft.NearestNfft(int(maxbw * float64(nfft) / fs))

	println(f, reso, maxbw, width)

	bibuf := make2[float64](wav.Properties().Nch, nfft)
	buf := make([]float64, nfft)
	X := make([]complex128, nfft/2+1)
	Y := make([]complex128, nfft/2+1)
	Z := make([]complex128, width)
	B := make([]complex128, width)
	win := slices.Clone(buf)
	window.Hann(win)

	fft := pffft.NewFFT(nfft)
	// fft2 := pffft.NewComplexFFT(width)
	fft2 := fourier.NewCmplxFFT(width)

	err := wav.GrainSeek(nil, int64(*foffset), bibuf)
	if err != nil {
		panic(err)
	}
	for ch := range bibuf {
		floats.Add(buf, bibuf[ch])
	}
	fft.Coefficients(X, buf)

	// Now for the fun part!
	frame := make2[float64](height, width)
	multo := make([]float64, nfft)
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
		frame = make2[float64](height, nfft/2)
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
		nbins := nfft/2 + 1
		sc := float64(nbins) / fs

		bandpasshann(multo, (f-bw/2)*sc, (f+bw/2)*sc)

		if imode == 5 {
			copy(frame[i], multo)
			continue
		}

		copy(Y, X)
		for w := range Y {
			Y[w] *= complex(multo[w], 0)
		}

		j := max(0, int((f-bw/2)*sc))
		clear(B)
		copy(B, Y[j:min(nbins, j+width)])
		fft2.Sequence(Z, B)

		for s := range frame[i] {
			switch imode {
			case 0:
				frame[i][s] = math.Log1p(cmplx.Abs(Z[s]))
			case 1:
				frame[i][s] = cmplx.Abs(Z[s])
			case 2:
				frame[i][s] = cmplx.Phase(Z[s])
			case 3:
				panic(`unimplemented`)
			case 4:
				panic(`unimplemented`)
			}
		}
	}
	dumpTexture(nil, frame, `asdf.png`)
}

func bandpasshann(out []float64, from, to float64) {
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
