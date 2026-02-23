#import "@preview/cetz:0.4.2"

#let intro-grid = cetz.canvas(length: 3cm, {
  import cetz.draw: *
  
  grid((0,0), (5,5), step: 1, stroke: gray + 0.2pt)
  
  line((0,0), (5,0), mark: (end: ">"), stroke: 0.5pt)
  line((0,0), (0,5), mark: (end: ">"), stroke: 0.5pt)
  
  line(
    (0,0), (0,1), (1,1), (2,1), (2,2), (3,2), (4,2), (4,3),
    stroke: blue + 1.5pt
  )
  
  for pt in ((0,0), (0,1), (1,1), (2,1), (2,2), (3,2), (4,2), (4,3)) { 
    circle(pt, radius: 2pt, fill: blue)
  }
})

#let levy-area = layout(ly =>
  cetz.canvas(length: (1 / 5) * ly.width, {
    import cetz.draw: *

    grid((0,0), (5,5), step: 1, stroke: gray + 0.2pt)

    merge-path(
      {
        line((0,0), (2,0), (2,3), (4,3))
        line((4,3), (0,0))
      },
      fill: rgb(0, 0, 255, 50),
      stroke: none
    )

    line((0,0), (2,0), (2,3), (4,3), stroke: blue + 1.5pt)
    line((0,0), (4,3), stroke: (paint: red, thickness: 1pt, dash: "dashed"))
  })
)

#let levy-curve-area = layout(ly =>
  cetz.canvas(length: (1 / 10) * ly.width, {
    import cetz.draw: *

    grid((0,0), (10,4), stroke: gray + 0.2pt)

    catmull(
      (0,0), (2,2.5), (4,1), (6,3), (8,2), (10,4),
      stroke: red + 1.5pt
    )

    line((0,0), (10,4), stroke: blue)
  })
)

#let unit-grid = layout(ly =>
  cetz.canvas(length: (1 / 10) * ly.width, {
    import cetz.draw: *

    grid((0,0), (10,4), step: 1, stroke: gray + 0.2pt)

    catmull(
      (0,0), (2,1.5), (4,1), (6,2.5), (8,2), (10,3),
      stroke: red + 1.2pt
    )

    line(
      (0,0), (0,1), (2,1), (2,2), (4,2), (4,1),
      (6,1), (6,3), (8,3), (8,2), (10,2), (10,3),
      stroke: blue + 1.5pt
    )
  })
)

#let refine-grid = layout(ly =>
  cetz.canvas(length: (1 / 10) * ly.width, {
    import cetz.draw: *

    grid((0,0), (10,4), step: 0.25, stroke: gray + 0.2pt)

    catmull(
      (0,0), (2,1.5), (4,1), (6,2.5), (8,2), (10,3),
      stroke: red + 1.5pt
    )

    line(
      (0,0), (0,0.25), (0.25,0.25), (0.25,0.5), (0.5,0.5),
      (0.5,0.75), (0.75,0.75), (0.75,1), (1,1), (1,1.25),
      (1.25,1.25), (1.5,1.25), (1.5,1.5), (2,1.5), (2.5,1.5),
      (2.5,1.25), (3,1.25), (3,1), (4,1), (4.5,1), (4.5,1.25),
      (5,1.25), (5,1.5), (5.5,1.5), (5.5,1.75), (6,1.75), (6,2.5),
      (6.5,2.5), (6.5,2.25), (7,2.25), (7,2), (7.5,2), (7.5,1.75),
      (8,1.75), (8,2), (8.5,2), (8.5,2.25), (9,2.25), (9,2.5),
      (9.5,2.5), (9.5,2.75), (10,2.75), (10,3),
      stroke: blue + 1.2pt
    )
  })
)