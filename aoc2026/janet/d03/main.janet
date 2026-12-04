(import cmd)

# (defn asbytes [&args]
#   (var accum (int/u64 0))
#   (eachp [i t] args
#     )
#   accum
#   )
# had to leave
(defn parse-input [inp]
  (def input-peg
    (comptime
      (peg/compile
        ~{:tile (set ".#")
          :pts (at-most 64 :tile)
          :bytes (cmt :pts ,asbytes)
          :ln (* (<- (some :bytes)) "\n")
          :main (some :ln)})))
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
