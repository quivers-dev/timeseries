# Text and regions

A region names a half-open interval of character positions and may carry
a word identifier. Experimental regions need not be words. A text whose
regions lack word identifiers can still be analyzed by region without
assigning word boundaries to the script. Region identifiers are in reading
order, irrespective of whether character positions increase or decrease
in the direction of reading.

```qvr
import std.data as D

export family Direction : Type
    constructor LeftToRight : Direction
    constructor RightToLeft : Direction

export record Region {ident : Int, start : Int, stop : Int, word : D.Option[Int]}
export record Text {direction : Direction, regions : D.List[Region]}

define find(regions : D.List[Region], position : Int) : D.Option[Region] !{} =
    case regions
        D.Nil =>
            return D.None
        D.Cons(region, rest) =>
            if position >= region.start && position < region.stop then
                return D.Some(region)
            else
                find(rest, position)

export define region_of(text : Text, position : Int) : D.Option[Region] !{} =
    find(text.regions, position)

export define word_of(text : Text, position : Int) : D.Option[Int] !{} =
    let member <- region_of(text, position)
    case member
        D.None =>
            return D.None
        D.Some(region) =>
            return region.word
```

```qvr
define region_fixture() : Bool !{} =
    let text : Text = {direction = RightToLeft, regions = D.Cons({ident = 0, start = 6, stop = 9, word = D.None}, D.Cons({ident = 1, start = 1, stop = 5, word = D.Some(7)}, D.Nil))}
    let first <- region_of(text, 8)
    let gap <- region_of(text, 5)
    let anonymous <- word_of(text, 6)
    case (first, gap, anonymous)
        (D.Some(region), D.None, D.None) =>
            return region.ident == 0
        _ =>
            return false

test "regions respect the text intervals and need no word identifier" =
    expect region_fixture()
```
