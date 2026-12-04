(import cmd)

(def c2d {"r" 0 "o" 1 "y" 2 "g" 3 "b" 4 "v" 5})

(defn parse-input [inp]
  (def input-peg
    (comptime
      (peg/compile
        ~{:color (<- (set "roygbv"))
          :dest (cmt :color ,|(c2d $))
          :main (some :dest)})))
  (peg/match input-peg inp))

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

(defn maxdist [cnts]
  (var accum 0)
  (var cur 0)
  (eachp [ii d] (order! (keys cnts))
    (+= accum (steplength d cur))
    (set cur d)
    (+= accum (* (- (cnts d) 1) (steplength d cur))))
  accum)

(cmd/main
  (cmd/fn
    [path (required :file)]
    (def in (-> path slurp parse-input))
    (print "Part 1: " (measure in))
    (print "Part 2: " (-> in counts maxdist))))

(use judge)
(deftest "examples-p1"
  (test (-> "roygbv" parse-input measure) 11)
  (test (-> "vbgyor" parse-input measure) 30)
  (test (-> "vvvvvv" parse-input measure) 35))

(deftest "examples-p2"
  (test (-> "vrvbvg" parse-input counts maxdist) 33)
  (test (-> "groovyyoyo" parse-input counts maxdist) 55)
  (test (-> "roygbvroygbvroygbv" parse-input counts maxdist) 103))
