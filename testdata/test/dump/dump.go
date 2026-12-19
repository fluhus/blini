// Tests the dump output.
package main

import (
	"fmt"
	"strconv"

	"github.com/fluhus/gostuff/gnum"
	"github.com/fluhus/gostuff/iterx"
)

func main() {
	if err := testDump("tmp/dump.txt"); err != nil {
		panic(err)
	}
	fmt.Println("OK!")
}

func testDump(file string) error {
	const tolerance = 0.0021

	want := []float64{0.02, 0.02, 0.04, 0.04, 0.02, 0.06}
	var got []float64
	for line, err := range iterx.LinesFile(file) {
		if err != nil {
			return err
		}
		x, err := strconv.ParseFloat(line, 64)
		if err != nil {
			return err
		}
		got = append(got, x)
	}
	if len(got) != len(want) {
		return fmt.Errorf("bad result length: %d, want %v", len(got), len(want))
	}
	for i := range got {
		if gnum.Diff(got[i], want[i]) > tolerance {
			return fmt.Errorf("got[%d]=%f, want %f", i, got[i], want[i])
		}
	}
	return nil
}
