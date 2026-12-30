// Search logic.

package main

import (
	"encoding/csv"
	"fmt"
	"io"
	"iter"
	"math/rand/v2"
	"os"
	"regexp"

	"github.com/fluhus/biostuff/formats/fasta"
	"github.com/fluhus/blini/libblini"
	"github.com/fluhus/gostuff/aio"
	"github.com/fluhus/gostuff/iterx"
	"github.com/fluhus/gostuff/ptimer"
	"github.com/fluhus/gostuff/snm"
)

const (
	unmatchedRef = "(unmatched)" // The "reference" value of an unmatched query.
)

// Main function for search operation.
func mainSearch() error {
	fmt.Fprintln(os.Stderr, "----------------")
	fmt.Fprintln(os.Stderr, "SEARCH OPERATION")
	fmt.Fprintln(os.Stderr, "----------------")
	db, err := libblini.ReadDataset[hashType](
		*rFile, *scale, true, ignoreShort, rGrouper)
	if err != nil {
		return err
	}

	fmt.Fprintln(os.Stderr, "Searching")
	var fout io.Writer
	if *oFile != "" {
		f, err := aio.Create(*oFile)
		if err != nil {
			return err
		}
		defer f.Close()
		fout = f
	} else {
		fout = io.Discard
	}
	out := csv.NewWriter(fout)
	defer out.Flush()

	out.Write([]string{"similarity", "query", "reference"})

	var matches int
	pt := ptimer.NewFunc(func(i int) string {
		return fmt.Sprintf("%d (%d matches)", i, matches)
	})
	// TODO(amit): Group fastas by query grouper.
	for g := range groupFastas(fasta.File(*qFile)) {
		if g.err != nil {
			return err
		}
		found := false
		for sr := range db.SearchMulti(g.seqs, *contn) {
			if sr.Similarity >= *minSim {
				matches++
				output := []string{
					fmt.Sprintf("%.0f%%", sr.Similarity*100),
					g.key,
					sr.Name,
				}
				out.Write(output)
				found = true
			}
		}
		if !found && *unmatched { // Report unmatched query.
			output := []string{"0%", string(g.key), unmatchedRef}
			out.Write(output)
		}
		pt.Inc()
	}
	pt.Done()

	return nil
}

// A group of fasta entries representing the contigs of a single genome.
type fastaGroup struct {
	seqs [][]byte
	key  string
	err  error
}

// Groups input fasta entries according to qGrouper.
func groupFastas(seq iter.Seq2[*fasta.Fasta, error]) iter.Seq[fastaGroup] {
	if qGrouper == nil {
		return func(yield func(fastaGroup) bool) {
			for fa, err := range seq {
				g := fastaGroup{[][]byte{fa.Sequence}, string(fa.Name), err}
				if !yield(g) {
					return
				}
			}
		}
	}
	return func(yield func(fastaGroup) bool) {
		grouped := iterx.GroupByKey2(seq, func(fa *fasta.Fasta, err error) string {
			// Non-nil error should always be on its own.
			// Return a key that's (kind of) unique.
			if err != nil {
				return fmt.Sprint(rand.Uint64())
			}
			return findString(qGrouper, string(fa.Name))
		})
		for g, k := range grouped {
			fas, err := iterx.CollectErr(g)
			seqs := snm.Slice(len(fas), func(i int) []byte {
				return fas[i].Sequence
			})
			if !yield(fastaGroup{seqs, k, err}) {
				return
			}
		}
	}
}

// Returns the first matching capturing group,
// or the entire match if there are no capturing groups.
func findString(re *regexp.Regexp, s string) string {
	// TODO(amit): This function is a duplicate, need to think of where to place one copy.
	m := re.FindStringSubmatch(s)
	if len(m) == 0 { // No match.
		return ""
	}
	if len(m) == 1 { // No capturing groups.
		return m[0]
	}
	return m[1] // First capturing group.
}
