(import cmd)

(defn parse-input [inp]
  (def input-peg
    (comptime
      (peg/compile
        '{:main (some 1)})))
  (peg/match input-peg inp))

(cmd/main
  (cmd/fn
    [path (required :file)]
    (def in (-> path slurp parse-input))
    (print "Part 1: ")
    (print "Part 2: ")))

(use judge)
(deftest "examples-p1"
  (test (let f `
#...#
.....
.....
.....
#...#
` (-> f parse-input count-squares)) 1)
  (test (let f `
.#..#
.....
.....
.#..#
.....
` (-> f parse-input count-squares)) 1)
  (test (let f `
.....
.....
.##..
.##..
.....
` (-> f parse-input count-squares)) 1)
  (test (let f `
#.###
.##.#
##.##
.#.#.
.##.#
` (-> f parse-input count-squares)) 1)
  (test (let f `
#..#
.##.
.##.
#..#
` (-> f parse-input count-squares)) 2)
  (test (let f `
#...#
.....
..#.#
.....
#.#.#
` (-> f parse-input count-squares)) 2)
  (test (let f `
#...#..
.......
..#...#
.......
#...#..
.......
..#...#
` (-> f parse-input count-squares)) 2)
  (test (let f `
.##..
.##.#
.....
#.##.
..##.
` (-> f parse-input count-squares)) 2)
  (test (let f `
#.#.#
.....
#.#.#
.....
#.#.#
` (-> f parse-input count-squares)) 5)
  (test (let f `
#####
#####
#####
#####
#####
` (-> f parse-input count-squares)) 30))

# (deftest "examples-p2"
#   (test ()))
