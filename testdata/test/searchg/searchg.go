// Tests the grouped search feature.
package main

import (
	"fmt"
	"regexp"

	"github.com/fluhus/gostuff/csvx"
)

func main() {
	if err := testSearch("tmp/search_g.csv"); err != nil {
		panic(err)
	}
	fmt.Println("OK!")
}

// Tests that each query part matched its reference.
func testSearch(file string) error {
	type entry struct {
		Similarity, Query, Reference string
	}
	queryPattern := regexp.MustCompile(`^(.+)_\d+$`)
	for row, err := range csvx.DecodeFileHeader[entry](file) {
		if err != nil {
			return err
		}
		match := queryPattern.FindStringSubmatch(row.Query)
		if match == nil {
			return fmt.Errorf("expected numeric suffix _<number> on query %q", row.Query)
		}
		if row.Reference != match[1] {
			return fmt.Errorf("query %q matched %q, want %q", row.Query, row.Reference, match[1])
		}
	}
	return nil
}
