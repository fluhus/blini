// Generates test data for Blini's CI tests.
package main

import (
	"fmt"
	"math/rand/v2"
	"slices"

	"github.com/fluhus/biostuff/formats/fasta"
	"github.com/fluhus/blini/paper/simul"
	"github.com/fluhus/gostuff/aio"
	"github.com/fluhus/gostuff/snm"
)

const (
	outDir = "testdata"
)

func main() {
	if err := genClustData(); err != nil {
		panic(err)
	}
	if err := genSearchData(); err != nil {
		panic(err)
	}
	if err := genDumpData(); err != nil {
		panic(err)
	}
	if err := genGroupSearchData(); err != nil {
		panic(err)
	}
	if err := genGroupClusterData(); err != nil {
		panic(err)
	}
}

// Generates dummy data for testing the clustering function.
func genClustData() error {
	const (
		nClusters = 3
		nElements = 3
		minLen    = 5000
		maxLen    = 10000
	)

	var fas []*fasta.Fasta
	for i := range nClusters {
		// Create cluster center.
		fa := &fasta.Fasta{
			Name:     fmt.Appendf(nil, "ref%d", i+1),
			Sequence: simul.RandSeq(minLen + rand.IntN(maxLen-minLen+1)),
		}
		fas = append(fas, fa)

		// Create elements.
		for j := range nElements {
			ssLen := len(fa.Sequence)/2 + rand.IntN(len(fa.Sequence)/2) - 1
			ss := &fasta.Fasta{
				Name:     fmt.Appendf(nil, "ref%d.%d", i+1, j+1),
				Sequence: simul.RandSubseq(fa.Sequence, ssLen),
			}
			ss.Sequence = simul.MutSeqPerc(ss.Sequence, 1)
			fas = append(fas, ss)
		}
	}

	shuffle(fas)

	return writeFasta(fas, outDir+"/clust.fa.zst")
}

// Generates dummy data for testing the search function.
func genSearchData() error {
	const (
		nRefs    = 3
		nQueries = 3
		minLen   = 5000
		maxLen   = 10000
	)

	var refs []*fasta.Fasta
	var queries []*fasta.Fasta
	for i := range nRefs {
		// Create reference sequence.
		fa := &fasta.Fasta{
			Name:     fmt.Appendf(nil, "ref%d", i+1),
			Sequence: simul.RandSeq(minLen + rand.IntN(maxLen-minLen+1)),
		}
		refs = append(refs, fa)

		// Create queries.
		for j := range nQueries {
			qLen := len(fa.Sequence)/2 + rand.IntN(len(fa.Sequence)/2) - 1
			q := &fasta.Fasta{
				Name:     fmt.Appendf(nil, "query%d.%d", i+1, j+1),
				Sequence: simul.RandSubseq(fa.Sequence, qLen),
			}
			q.Sequence = simul.MutSeqPerc(q.Sequence, 2)
			queries = append(queries, q)
		}
	}

	// Add some queries that match nothing.
	for i := range nQueries {
		// Half the length of a ref sequence.
		ssLen := (minLen + rand.IntN(maxLen-minLen+1)) / 2
		q := &fasta.Fasta{
			Name:     fmt.Appendf(nil, "query%d.%d", nRefs+1, i+1),
			Sequence: simul.RandSeq(ssLen),
		}
		queries = append(queries, q)
	}

	shuffle(refs)
	shuffle(queries)

	if err := writeFasta(refs, outDir+"/refs.fa.zst"); err != nil {
		return err
	}
	return writeFasta(queries, outDir+"/queries.fa.zst")
}

// Generates dummy data for testing the distance-dump function.
func genDumpData() error {
	const (
		seqLen  = 10000
		mutPerc = 2
		mutNucs = seqLen * mutPerc / 100
	)
	s := newSNPer(seqLen)
	a := simul.RandSeq(seqLen)
	b := s.mutate(a, mutNucs)
	c := s.mutate(a, mutNucs)
	d := s.mutate(b, mutNucs)

	return writeFasta([]*fasta.Fasta{
		{Name: []byte("a"), Sequence: a},
		{Name: []byte("b"), Sequence: b},
		{Name: []byte("c"), Sequence: c},
		{Name: []byte("d"), Sequence: d},
	}, outDir+"/dump.fa.zst")
}

// Generates dummy data for testing the search function with grouping.
func genGroupSearchData() error {
	const (
		nRefs  = 3
		nParts = 5
		seqLen = 10000
	)

	var fas []*fasta.Fasta
	for i := range nRefs {
		fa := &fasta.Fasta{
			Sequence: simul.RandSeq(seqLen),
			Name:     fmt.Appendf(nil, "ref%d", i+1),
		}
		fas = append(fas, splitFasta(fa, nParts)...)
	}

	return writeFasta(fas, outDir+"/search_g.fa.zst")
}

// Generates dummy data for testing the clustering function with grouping.
func genGroupClusterData() error {
	const (
		nClusters = 3
		nElements = 3
		nParts    = 5
		seqLen    = 10000
	)

	var fas [][]*fasta.Fasta // Each element is one sequence's parts.
	for i := range nClusters {
		seq := simul.RandSeq(seqLen)
		name := fmt.Sprint("ref", i+1)
		for j := range nElements {
			fa := &fasta.Fasta{
				Sequence: simul.MutSeqPerc(seq, 1),
				Name:     fmt.Append(nil, name, ".", j+1),
			}
			fas = append(fas, splitFasta(fa, nParts))
		}
	}
	snm.Shuffle(fas)

	return writeFasta(slices.Concat(fas...), outDir+"/clust_g.fa.zst")
}

// Shuffles a slice.
func shuffle[T any](a []T) {
	rand.Shuffle(len(a), func(i, j int) {
		a[i], a[j] = a[j], a[i]
	})
}

// Creates mutually exclusive SNPs.
type snper struct {
	p []int
}

func newSNPer(n int) *snper {
	return &snper{rand.Perm(n)}
}

func (s *snper) mutate(b []byte, n int) []byte {
	b = slices.Clone(b)
	for _, i := range s.p[:n] {
		b[i] = simul.MutNuc(b[i])
	}
	s.p = s.p[n:]
	return b
}

// Splits a fasta sequence into n equal parts with numbered names.
func splitFasta(fa *fasta.Fasta, n int) []*fasta.Fasta {
	var result []*fasta.Fasta
	ln := len(fa.Sequence)
	for i := range n {
		seq := fa.Sequence[ln*i/n : ln*(i+1)/n]
		name := fmt.Appendf(nil, "%s_%d", fa.Name, i+1)
		result = append(result, &fasta.Fasta{name, seq})
	}
	return result
}

// Writes the given fasta entries to a file.
func writeFasta(fas []*fasta.Fasta, file string) error {
	f, err := aio.Create(file)
	if err != nil {
		return err
	}
	defer f.Close()
	for _, fa := range fas {
		if err := fa.Write(f); err != nil {
			return err
		}
	}
	return nil
}
