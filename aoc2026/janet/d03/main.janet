(import cmd)

(def treebyte (first (string/bytes `#`)))

(defn asbyte [s]
  (var accum 0)
  (eachp [i t] s
    (when (= t treebyte)
      (+= accum (math/exp2 i))))
  accum)

(defn parse-input [inp]
  (def input-peg
    (comptime
      (peg/compile
        ~{:tile (+ `.` `#`)
          :pts (<- (between 1 8 :tile))
          :byte (cmt :pts ,asbyte)
          :ln (* (some :byte) "\n")
          :main (some :ln)})))
  (peg/match input-peg inp))

(cmd/main
  (cmd/fn
    [path (required :file)]
    (def in (-> path slurp parse-input))
    (pp in)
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
