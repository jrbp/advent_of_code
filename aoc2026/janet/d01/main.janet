(import cmd)

(defn parse-input [path]
  (def input-peg
    (comptime
      (peg/compile
        '{:id (number (some :d))
          :main (some (* :id "\n"))})))
  (peg/match input-peg (slurp path)))

(defn counts [ids]
  (reduce
    |(put $0 $1
          (match (get $0 $1)
            nil 1
            n (+ n 1)))
    @{} ids))

(defn extreme-n [order args &opt n]
  (default n 3)
  (defn _rf [accum el]
    (var _el el)
    (eachp [ii ael] accum
      (when (or (nil? ael) (order _el ael))
        (put accum ii _el)
        (set _el ael)))
    accum)
  (reduce
    _rf (array/new-filled n) args))

(defn byval [order ds]
  (fn [k1 k2]
    (order (get ds k1)
           (get ds k2))))

(cmd/main
  (cmd/fn
    [path (required :file)]
    (def in (parse-input path))
    (def cnts (counts in))
    (def common (extreme-n (byval > cnts) (keys cnts) 3))
    (print "Part 1: " (* ;common))
    (def rare (extreme-n (byval < cnts) (keys cnts) 3))
    (print "Part 2: " (* ;rare))))

(use judge)
(deftest "examples"
  (def ex-path "../../inputs/d01/example")
  (def ex-in (parse-input ex-path))
  (def ex-cnts (counts ex-in))
  (def common (extreme-n (byval > ex-cnts) (keys ex-cnts) 3))
  (test (* ;common) 186276)
  (def rare (extreme-n (byval < ex-cnts) (keys ex-cnts) 3))
  (test (* ;rare) 193050))
