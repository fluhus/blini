// Tests the grouped clustering feature.
package main

import (
	"fmt"
	"slices"

	"github.com/fluhus/gostuff/jio"
)

func main() {
	if err := testClusters(); err != nil {
		panic(err)
	}
	fmt.Println("OK!")
}

func testClusters() error {
	var result struct {
		ByName   [][]string
		ByNumber [][][]int
	}
	if err := jio.Read("tmp/cluster_g.json", &result); err != nil {
		return err
	}

	want := [][]string{
		{"ref1.1", "ref1.2", "ref1.3"},
		{"ref2.1", "ref2.2", "ref2.3"},
		{"ref3.1", "ref3.2", "ref3.3"},
	}
	if len(result.ByNumber) != len(result.ByName) {
		return fmt.Errorf("got %d clusters by number and %d by name",
			len(result.ByNumber), len(result.ByName))
	}
	for i, names := range result.ByName {
		if len(result.ByNumber[i]) != len(names) {
			return fmt.Errorf("cluster %d has %d members by number and %d by name",
				i, len(result.ByNumber[i]), len(names))
		}
		slices.Sort(names)
	}
	slices.SortFunc(result.ByName, slices.Compare)
	if !slices.EqualFunc(result.ByName, want, slices.Equal) {
		return fmt.Errorf("unexpected clusters: got %v, want %v", result.ByName, want)
	}

	nParts := len(result.ByNumber[0][0])
	if nParts == 0 {
		return fmt.Errorf("empty part group")
	}
	var numbers []int
	for _, cluster := range result.ByNumber {
		for _, group := range cluster {
			if len(group) != nParts {
				return fmt.Errorf("got %d parts in %v, want %d", len(group), group, nParts)
			}
			for i, n := range group {
				if n != group[0]+i {
					return fmt.Errorf("nonconsecutive parts: %v", group)
				}
			}
			numbers = append(numbers, group...)
		}
	}

	slices.Sort(numbers)
	for i, n := range numbers {
		if n != i {
			return fmt.Errorf("unexpected part number: got %d, want %d", n, i)
		}
	}
	return nil
}
