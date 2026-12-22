package main

import (
	"image"
	"image/color"
	"image/png"
	"math"
	"os"

	"golang.org/x/exp/constraints"
)

// mix is a linear interpolation.
func mix[F constraints.Float](a, b, x F) F {
	return a*(1-x) + b*x
}

func unmix[F constraints.Float](a, b, x F) F {
	return (x - a) / (b - a)
}

func clamp[T constraints.Ordered](a, b, x T) T {
	return max(a, min(b, x))
}

func logunmix(a, b, x float64) float64 {
	return math.Log(x/a) / math.Log(b/a)
}
func logmix(a, b, x float64) float64 {
	return a * math.Pow(b/a, x)
}

func make2[T any](j, i int) (v [][]T) {
	v = make([][]T, j)
	for j := range j {
		v[j] = make([]T, i)
	}
	return
}

func bitsafe(v float64) float64 {
	if v != v || math.IsInf(v, 0) {
		return 0
	}
	return v
}

func dumpTexture[T constraints.Integer | constraints.Float](err error, data [][]T, topath string) error {
	type S = []T
	n, x := data[0][0], data[0][0]
	for _, s := range data {
		for _, e := range s {
			n = min(n, e)
			x = max(x, e)
		}
	}

	height := len(data[0])
	width := len(data)

	scale := 255.0 / float64(x-n)
	offset := float64(-n) * scale

	img := image.NewGray(image.Rect(0, 0, width, height))
	for x := range width {
		for y := range height {
			v := float64(data[x][y])*scale + offset
			img.SetGray(x, height-y, color.Gray{Y: uint8(max(0, min(255, v+0.5)))})
		}
	}

	file, err := os.Create(topath)
	if err != nil {
		return err
	}
	return png.Encode(file, img)
}

func grainwrap(nfft int, x float64) float64 {
	nf := float64(nfft)
	r := math.Mod(x+nf/2, nf)
	if r < 0 {
		r += nf
	}
	return r - nf/2
}
