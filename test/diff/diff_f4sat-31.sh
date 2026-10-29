#!/usr/bin/env bash

file=f4sat-31

source test/diff/diff_source.sh

$(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.1.res \
      -S -g 2 -l 2 -t 1
if [ $? -gt 0 ]; then
    print_exit 1
fi

diff test/diff/$file.1.res output_files/$file.res
if [ $? -gt 0 ]; then
    print_exit 2
fi

rm test/diff/$file.1.res

$(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.21.res \
      -S -g 2 -l 2 -t 2
if [ $? -gt 0 ]; then
    print_exit 21
fi

diff test/diff/$file.21.res output_files/$file.res
if [ $? -gt 0 ]; then
    print_exit 22
fi

rm test/diff/$file.21.res

$(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.41.res \
      -S -g 2 -l 44 -t 1
if [ $? -gt 0 ]; then
    print_exit 41
fi

diff test/diff/$file.41.res output_files/$file.res
if [ $? -gt 0 ]; then
    print_exit 42
fi

rm test/diff/$file.41.res

$(pwd)/msolve -f input_files/$file.ms -o test/diff/$file.61.res \
      -S -g 2 -l 44 -t 2
if [ $? -gt 0 ]; then
    print_exit 61
fi

diff test/diff/$file.61.res output_files/$file.res
if [ $? -gt 0 ]; then
    print_exit 62
fi

rm test/diff/$file.61.res

# The saturation first finds x - 1, then proves x is already invertible.
tmpdir=$(mktemp -d) || print_exit 81
trap 'rm -rf "$tmpdir"' EXIT
cat > "$tmpdir/input.ms" <<'EOF'
x, y
1073741827
x^2-x,
y,
x
EOF
cat > "$tmpdir/expected.res" <<'EOF'
#Reduced Groebner basis data
#---
#field characteristic: 1073741827
#variable order:       x, y
#monomial order:       graded reverse lexicographical
#length of basis:      2 elements sorted by increasing leading monomials
#---
[1*y^1,
1*x^1+1073741826]:
EOF

runner=()
if command -v timeout >/dev/null 2>&1; then
    runner=(timeout 30)
fi
"${runner[@]}" "$(pwd)/msolve" -f "$tmpdir/input.ms" -o "$tmpdir/actual.res" \
      -S -g 2 -l 2 -t 1 || print_exit 82
diff "$tmpdir/actual.res" "$tmpdir/expected.res" || print_exit 83

normal_exit
