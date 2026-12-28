// Clustering logic.

package main

import (
	"fmt"
	"os"

	"github.com/fluhus/biostuff/formats/fasta"
	"github.com/fluhus/blini/libblini"
	"github.com/fluhus/gostuff/aio"
	"github.com/fluhus/gostuff/jio"
	"github.com/fluhus/gostuff/sets"
	"github.com/fluhus/gostuff/snm"
)

// Main function for clustering operation.
func mainCluster() error {
	fmt.Fprintln(os.Stderr, "--------------------")
	fmt.Fprintln(os.Stderr, "CLUSTERING OPERATION")
	fmt.Fprintln(os.Stderr, "--------------------")
	fmt.Fprintln(os.Stderr, "Scale:", *scale)
	fmt.Fprintln(os.Stderr, "Min sim:", *minSim)

	if *unmatched {
		return fmt.Errorf("flag -u is for search, not for clustering")
	}

	db, err := libblini.ReadDataset[hashType](
		*qFile, *scale, true, ignoreShort, qGrouper)
	if err != nil {
		return err
	}

	fmt.Fprintln(os.Stderr, "Clustering")
	clusters := db.Cluster(*minSim, *contn)

	if *oFile != "" {
		fmt.Fprintln(os.Stderr, "Generating output")

		// Create clusters by names.
		byName := snm.SliceToSlice(clusters, func(c []int) []string {
			return snm.SliceToSlice(c, func(i int) string {
				return db.Sketch(i).Name()
			})
		})

		jsonOutput := map[string]any{
			"byNumber": clusters,
			"byName":   byName,
		}
		reps := sets.Of(snm.SliceToSlice(clusters,
			func(a []int) int { return a[0] })...)

		// Convert group IDs to sequence IDs.
		// In grouped mode, multiple fasta sequences get grouped into one sketch.
		// Assumes each group's sequences are consecutive.
		if qGrouper != nil {
			groupMembers := groupMembership(db)
			jsonOutput["byNumber"] = clustersToGroupMembers(clusters, groupMembers)

			// Reps contains group IDs. Convert to sequence IDs.
			newReps := sets.Set[int]{}
			for g := range reps {
				newReps.Add(groupMembers[g]...)
			}
			reps = newReps
		}

		if err := jio.Write(*oFile+".json", jsonOutput); err != nil {
			return err
		}

		// Fasta output.
		fout, err := aio.Create(*oFile + ".fasta")
		if err != nil {
			return err
		}
		defer fout.Close()
		i := -1
		for fa, err := range fasta.File(*qFile) {
			if err != nil {
				return err
			}
			if len(reps) == 0 {
				break
			}
			i++
			if reps.Has(i) {
				if err := fa.Write(fout); err != nil {
					return err
				}
			}
		}
		fmt.Fprintln(os.Stderr, "Cluster assignment:    ", *oFile+".json")
		fmt.Fprintln(os.Stderr, "Representative genomes:", *oFile+".fasta")
	} else {
		fmt.Fprintln(os.Stderr, "No output")
	}

	return nil
}

// Returns the sequence IDs of members in each group.
func groupMembership(db *libblini.Dataset[hashType]) [][]int {
	result := make([][]int, db.Len())
	cur := 0
	for i := range result {
		group := make([]int, db.Sketch(i).NSeq())
		if len(group) == 0 { // Assertion.
			panic(fmt.Sprintf("group %v (%v) has 0 sequences",
				i, db.Sketch(i).Name()))
		}
		for j := range group {
			group[j] = cur
			cur++
		}
		result[i] = group
	}
	return result
}

// Replaces each group ID with a slice of its member sequence IDs.
func clustersToGroupMembers(clusters, groups [][]int) [][][]int {
	return snm.Slice(len(clusters), func(i int) [][]int {
		return snm.Slice(len(clusters[i]), func(j int) []int {
			return groups[clusters[i][j]]
		})
	})
}
