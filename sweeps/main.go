package main

import (
	"io"
	"math"

	"github.com/neputevshina/nanowarp-lab/common"
	"github.com/neputevshina/nanowarp-lab/common/window"
	"github.com/neputevshina/nanowarp/dspio"
	"github.com/neputevshina/pffft"
	"gonum.org/v1/gonum/cmplxs"
)

func main() {
	const fs = 48000
	const nfft = 4096
	const nbins = nfft/2 + 1
	fft := pffft.NewFFT(nfft)

	var frames1 [][]float64
	var frames2 [][]float64

	// TODO Hz values are broken.
	s1 := dspio.NewOfflineGrainReader(nfft, nfft/4/8, newsweep(fs, 20, fs/2, 2*fs))
	s2 := dspio.NewOfflineGrainReader(nfft, nfft/4, newsweep(fs, 20, fs/2, 8*2*fs))

	common.StftHandle(s1, nil, fft, [][]float64{window.Kaiser(nfft, 3)}, 0, 0, func(out [][]complex128, frames [][][][]complex128, preanalyze bool) {
		ue := make([]float64, nbins)
		cmplxs.Abs(ue, frames[0][0][0])
		frames1 = append(frames1, ue)
	})

	common.StftHandle(s2, nil, fft, [][]float64{window.Kaiser(nfft, 3)}, 0, 0, func(out [][]complex128, frames [][][][]complex128, preanalyze bool) {
		ue := make([]float64, nbins)
		cmplxs.Abs(ue, frames[0][0][0])
		frames2 = append(frames2, ue)
	})

	// FIXME Unsync
	// for t := range frames1 {
	// 	for w := range nbins {
	// 		if frames2[t][w] > 0 {
	// 			frames1[t][w] /= frames2[t][w]
	// 		} else {
	// 			// frames1[t][w] = 0
	// 		}
	// 	}
	// }

	dumpTexture(nil, frames1, `short.png`)
	dumpTexture(nil, frames2, `long.png`)
}

type sweepreader struct {
	tsa, now     float64
	fromhz, tohz float64

	fs float64
}

func (s *sweepreader) SignalRead(prr error, buf [][]float64) (n int, err error) {
	if prr != nil {
		return 0, prr
	}
	if s.now >= s.tsa {
		return 0, io.EOF
	}
	c := s.now
	for {
		i := int(s.now - c)
		if s.now >= s.tsa || i >= len(buf[0]) {
			return int(s.tsa - c), nil
		}
		// SLOP: I've consulted with ChatGPT on how to do that and it decided I
		// need integrated phase.
		ratio := math.Log(s.tohz / s.fromhz)
		phase := 2 * math.Pi * (s.tsa / s.fs) / ratio *
			s.fromhz * (math.Pow(s.tohz/s.fromhz, s.now/s.tsa) - 1) // Almost logmix :(
		buf[0][i] = math.Cos(phase)
		s.now++
	}
}

func (s *sweepreader) NchRead() int { return 1 }

func newsweep(fs, fromhz, tohz float64, lensa int) *sweepreader {
	return &sweepreader{fromhz: fromhz, tohz: tohz, tsa: float64(lensa), fs: fs}
}

var _ dspio.SignalReader = &sweepreader{}
