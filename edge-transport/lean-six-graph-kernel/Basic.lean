import Core
import Packed
namespace SixDistance
set_option maxRecDepth 100000
set_option maxHeartbeats 0

def site (i : Nat) : Site := (i/144,(i/12)%12,i%12)
def index (p : Site) : Nat := 144*p.1+12*p.2.1+p.2.2
def advance (i d : Nat) : Nat := index (add (site i) (shift d 1))
def retreat (i d : Nat) : Nat := index (add (site i) (shift d 11))
def q (a : Nat → Int) (i d : Nat) : Int := a (3*i+d)
def high (b : Bool) (i : Nat) : Bool := plus (site i) != b
def dirs : List Nat := [0,1,2]
def Q : Int := 1000000000
def grad (p : Nat → Int) (e : Array Int) (i d : Nat) : Int :=
 Q*e[d]! + p (advance i d) - p i
def checkVertex (f p : Nat → Int) (e : Array Int) (i : Nat) : Bool :=
  (dirs.map (fun d => q f (retreat i d) d - q f i d)).sum == 0 &&
  dirs.all (fun d => let j := advance i d
    ((high false i && high false j) || q f i d == 0) &&
    (!(high true i && high true j) || grad p e i d == 0))
def dualRow (f : Nat → Int) (e : Array Int) (i : Nat) : Int :=
 (dirs.map (fun d => let z := q f i d; 2*Q*e[d]!*z-z*z)).sum
def upperWeight (i j : Nat) : Int :=
 if high true i && high true j then 0 else if high true i || high true j then 2 else 1
def primalRow (p : Nat → Int) (e : Array Int) (i : Nat) : Int :=
 (dirs.map (fun d => let z := grad p e i d; upperWeight i (advance i d)*z*z)).sum
def sites : List Nat := List.range 1728
def e0 : Array Int := #[1,1,1]
def e1 : Array Int := #[1,-1,0]
def den (norm : Int) : Int := 1728*Q*Q*norm
def chunk (j : Nat) : List Nat := (List.range 12).map (fun i => 12*j+i)
end SixDistance
