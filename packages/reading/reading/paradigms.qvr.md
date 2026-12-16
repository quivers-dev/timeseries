# Display contingencies

In a moving-window experiment, the display depends on the current gaze.
Let the window extend $a$ positions backward and $b$ positions forward
in the reading direction. Its inclusive endpoints at gaze $g$ are
$g-a$ and $g+b$ when physical positions increase in the direction of reading.
The endpoints are bounded by the visible text. In a boundary experiment,
the preview remains while all previous fixations stay before the boundary
in reading order.

```qvr
import reading as R
import std.data as D

export record Window {low : Int, high : Int}

export define moving_window(
    direction : R.Direction, gaze : Int, backward : Int, forward : Int, end : Int,
) : Window !{} =
    case direction
        R.LeftToRight =>
            return {low = max(0, gaze - backward), high = min(end, gaze + forward)}
        R.RightToLeft =>
            return {low = max(0, gaze - forward), high = min(end, gaze + backward)}

export define before_boundary(fixations : D.List[Int], boundary : Int) : Bool !{} =
    case fixations
        D.Nil =>
            return true
        D.Cons(position, rest) =>
            if position >= boundary then
                return false
            else
                before_boundary(rest, boundary)
```

```qvr
define visibility_example() : Bool !{} =
    let window <- moving_window(R.LeftToRight, 20, 3, 14, 60)
    let mirrored <- moving_window(R.RightToLeft, 20, 3, 14, 60)
    let preview <- before_boundary(D.Cons(20, D.Cons(39, D.Nil)), 40)
    let revealed <- before_boundary(D.Cons(20, D.Cons(40, D.Nil)), 40)
    return window.low == 17 && window.high == 34 && mirrored.low == 6 && mirrored.high == 23 && preview && not revealed

test "visibility follows gaze and the direction of the display" =
    expect visibility_example()
```
