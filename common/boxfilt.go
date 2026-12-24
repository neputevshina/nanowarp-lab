package common

// Box is a 1-dimensional moving average (box blur) filter.
type Box struct {
	ring    []float64
	n, j    int
	avg, fn float64
}

func NewBox(length int) *Box {
	f := &Box{}
	f.ring = make([]float64, length)
	f.n = length
	f.fn = float64(length)
	f.j = 0
	return f
}

func (f *Box) Resize(n int) {
	if n > len(f.ring) {
		panic(`n > len`)
	}
	f.n = n
	f.fn = float64(n)
	f.j = 0
}

func (f *Box) Reset() {
	f.j = 0
	clear(f.ring[:])
	f.avg = 0
}

func (f *Box) Insert(v float64) {
	f.avg += (v - f.ring[f.j]) / f.fn
	f.ring[f.j] = v
	f.j = (f.j + 1) % f.n
}

func (f *Box) Take() (avg, delay float64) {
	return f.avg, f.ring[f.j]
}

func (f *Box) Filt(v float64) float64 {
	f.Insert(v)
	avg, _ := f.Take()
	return avg
}

func (f *Box) Size() int { return f.n }
