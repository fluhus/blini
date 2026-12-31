# Runs Blini on the generated test data.

set -eo pipefail

dir=testdata

mkdir -p tmp
blini -q $dir/clust.fa.zst -o tmp/clust -c
blini -r $dir/refs.fa.zst -q $dir/queries.fa.zst -o tmp/search.csv -c
blini -r $dir/refs.fa.zst -q $dir/queries.fa.zst -o tmp/search_u.csv -c -u
blini -r $dir/refs.fa.zst -o tmp/ref
blini -r tmp/ref.blini -q $dir/queries.fa.zst -o tmp/search2.csv -c
blini -r tmp/ref.blini -q $dir/queries.fa.zst -o tmp/search2_u.csv -c -u

if [ "$1" == "2" ] || [ "$1" == "x" ]; then
  blini -d -q $dir/dump.fa.zst -o tmp/dump.txt
fi
if [ "$1" == "2" ] || [ "$1" == "x" ]; then
  blini -c -gr 'ref\d+' -r $dir/search_g.fa.zst -q $dir/search_g.fa.zst -o tmp/search_g.csv
  blini -gq 'ref\d+\.\d+' -q $dir/clust_g.fa.zst -o tmp/cluster_g
fi

echo "Done. You can find the results in the tmp/ directory."
