(import cmd)

(def c2d {"r" 0 "o" 1 "y" 2 "g" 3 "b" 4 "v" 5})

(defn parse-input [path]
  (def input-peg
    (comptime
      (peg/compile
        ~{:color (<- (set "roygbv"))
          :dest (cmt :color ,|(c2d $))
          :main (some :dest)})))
  (peg/match input-peg (slurp path)))

(defn measure [progn]
  (defn _rf [[dist pos] dest]
    (def step (match (mod (- dest pos) 6)
                0 6
                n n))
    [(+ dist step) dest])
  (first (reduce _rf [0 0] progn)))

(cmd/main
  (cmd/fn
    [path (required :file)]
    (def in (parse-input path))
    (def dist (measure in))
    (print "Part 1: " dist)))

(use judge)
(deftest "examples"
  (test (->> "../../inputs/d02/example_0" parse-input measure) 11)
  (test (->> "../../inputs/d02/example_1" parse-input measure) 30)
  (test (->> "../../inputs/d02/example_2" parse-input measure) 35))
