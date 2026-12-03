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

(defn steplength [dest pos]
  (match (mod (- dest pos) 6)
    0 6
    n n))
(defn steplength-from [pos]
  (fn [dest]
    (steplength dest pos)))

(defn measure [progn]
  (defn _rf [[dist pos] dest]
    (def step (steplength dest pos))
    [(+ dist step) dest])
  (first (reduce _rf [0 0] progn)))

(defn counts [ids]
  (reduce
    |(put $0 $1
          (match (get $0 $1)
            nil 1
            n (+ n 1)))
    @{} ids))

(defn argextreme [order dst]
  (extreme |(order (get dst $0) (get dst $1)) (keys dst)))

(defn order! [dests &opt init]
  (default init 0)
  (if (empty? dests)
    []
    (do
      (def nk (argextreme |(> ;(map (steplength-from init) $&)) dests))
      (def nv (get dests nk))
      @[nv ;(order! (array/remove dests nk) nv)])))

(cmd/main
  (cmd/fn
    [path (required :file)]
    (def in (parse-input path))
    (def dist (measure in))
    (print "Part 1: " dist)
    (def cnts (counts in))
    (def ordr (order! (keys cnts)))
    # (def maxdist ())
    ))

(use judge)
(deftest "examples-p1"
  (test (->> "../../inputs/d02/example_0" parse-input measure) 11)
  (test (->> "../../inputs/d02/example_1" parse-input measure) 30)
  (test (->> "../../inputs/d02/example_2" parse-input measure) 35))

# (deftest "examples-p2"
#   (test (->> "../../inputs/d02/example_0" parse-input measure) 11)
#   (test (->> "../../inputs/d02/example_1" parse-input measure) 30)
#   (test (->> "../../inputs/d02/example_2" parse-input measure) 35))

