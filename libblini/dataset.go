// Package libblini provides reusable code for the blini algorithm.
package libblini

import (
	"iter"

	"github.com/fluhus/blini/sketching"
	"github.com/fluhus/gostuff/sets"
	"github.com/fluhus/gostuff/snm"
	"golang.org/x/exp/constraints"
	"golang.org/x/exp/maps"
)

const (
	kmerLen     = 21       // K-mer length.
	idxScale    = 4        // What ratio of the hashes is used for the index.
	indexSuffix = ".blini" // Suffix of pre-sketched files.
)

// Dataset holds sketches, metadata and index.
type Dataset[T constraints.Unsigned] struct {
	sketches [][]T               // Frac min hash sketches.
	lens     []int               // Sequence lengths.
	names    []string            // Sequence names.
	scale    uint64              // Kmer selection scale.
	idx      *sketching.Index[T] // Search index.
	ignored  sets.Set[int]       // Serial numbers of ignored sequences.
	nseq     []int               // Number of input sequences grouped into each sketch.
}

// SearchResult is a single match between a query and a reference sequence.
type SearchResult struct {
	I          int     // Reference serial number, 0-based.
	Name       string  // Reference name.
	Similarity float64 // Between 0-1.
}

// Search sketches seq and and looks it up in the dataset.
func (d *Dataset[T]) Search(seq []byte, contn bool) iter.Seq[SearchResult] {
	s := &Sketch[T]{
		h:     sketching.Sketch[T](seq, kmerLen, d.scale),
		ln:    len(seq),
		scale: d.scale,
	}
	return d.SearchSketch(s, contn)
}

// SearchMulti sketches seqs and and looks them up in the dataset
// as one entry.
func (d *Dataset[T]) SearchMulti(seqs [][]byte, contn bool) iter.Seq[SearchResult] {
	// TODO(amit): Consider moving the multi logic into sketching.Sketch.
	// Creating a set after a set was used inside Sketch creates more hashing
	// costs.
	h := sets.Set[T]{}
	ln := 0
	for _, s := range seqs {
		h.Add(sketching.Sketch[T](s, kmerLen, d.scale)...)
		ln += len(s)
	}
	s := &Sketch[T]{
		h:     snm.Sorted(maps.Keys(h)),
		ln:    ln,
		scale: d.scale,
	}
	return d.SearchSketch(s, contn)
}

// SearchSketch looks up a sketch in the dataset.
func (d *Dataset[T]) SearchSketch(s *Sketch[T], contn bool) iter.Seq[SearchResult] {
	if d.idx == nil {
		panic("this dataset was created with no search index")
	}
	return func(yield func(SearchResult) bool) {
		for _, i := range d.idx.Search(s.h) {
			sim := similarity(s.h, d.sketches[i], s.ln, d.lens[i], contn)
			sr := SearchResult{
				I:          i,
				Name:       d.names[i],
				Similarity: sim,
			}
			if !yield(sr) {
				return
			}
		}
	}
}

// Sketch returns a clone of the i'th sketch.
func (d *Dataset[T]) Sketch(i int) *Sketch[T] {
	return &Sketch[T]{
		h:     d.sketches[i],
		ln:    d.lens[i],
		name:  d.names[i],
		scale: d.scale,
		nseq:  d.nseq[i],
	}
}

// Len returns the number of sketches in the dataset.
func (d *Dataset[T]) Len() int {
	return len(d.sketches)
}

// Re-builds this dataset's index using only the sketches at the given positions.
func (d *Dataset[T]) reindex(ii []int) {
	d.idx = sketching.NewIndex[T](idxScale)
	for _, i := range ii {
		d.idx.Add(d.sketches[i], i)
	}
	d.idx.Finalize()
}

// IsIgnored returns whether the i'th sequence was ignored
// when building this dataset.
func (d *Dataset[T]) IsIgnored(i int) bool {
	return d.ignored.Has(i)
}
