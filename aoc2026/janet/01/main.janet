(import cmd)

(defn _rf [[top counts mintop] id]
  (def cnt
    (match (get counts id)
      nil 1
      n (+ n 1)))
  (put counts id cnt)
  (if (<= cnt mintop) # not keeping track of ties! (would need buffer of extra ids)
    [top counts mintop]
    (do
      (def newtop
        (if (has-value? top id)
          top
          (slice
            (sorted-by |(get counts $ 0) [id ;top])
            1)))
      (def newmin (get counts (first newtop) 0))
      [newtop counts newmin])))

(defn get-common [ids &opt num]
  (default num 3)
  (first (reduce _rf [(array/new-filled num) @{} 0] ids)))


(def input-peg
  (peg/compile
    '{:id (number (some (range "09")))
      :ln (* :id "\n")
      :main (some :ln)}))
(defn parse-input [path]
  (with [f (file/open path :r)]
    (peg/match input-peg (file/read f :all))))
# (def input-peg (peg/compile '(number (some (range "09")))))
# (defn parse-input [path]
#   (with [f (file/open path :r)]
#     (map |(first (peg/match input-peg $))
#          (file/lines f))))

(cmd/main
  (cmd/fn
    [path (required :file)]
    (def in (parse-input path))
    (def common (get-common in))
    (pp common)
    (pp (reduce * 1 common))))
