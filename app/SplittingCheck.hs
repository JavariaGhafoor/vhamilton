-- | Emit compiled circuits under both splittings, for checking against a
-- matrix reference (test/test_splitting.py).
--
-- For each example process, each level n and each splitting, prints one JSON
-- object per line with the process, its schedule terms (one Atom each, in
-- schedule order), the valuation, the number of atoms in the compiled
-- schedule and the OpenQASM of the circuit.
--
-- Usage:  splitting-check
module Main where

import qualified Data.Aeson as A
import qualified Data.ByteString.Lazy.Char8 as BL
import qualified Data.Map.Strict as M
import Numeric.Natural (Natural)

import Compiler (Splitting(..), compileSplitWith)
import ExamplesChem (pauliParamProc)
import Qasm (emit)
import Semantics (canonicalSchedule, sch, strangSchedule)
import Syntax (Clifford(..), Proc(..), Action(..), BareAction(..), Valuation, (⊕), (∥))

act :: BareAction -> Proc
act = Atom . Bare

-- | Z(alpha) ∥ X(beta): two noncommuting one-qubit terms.
zx :: Proc
zx = act (DeltaParam 0 "alpha" ⊕ NegDeltaParam 0 "alpha")
       ∥ Atom (Conj H (Bare (DeltaParam 0 "beta" ⊕ NegDeltaParam 0 "beta")))

-- | The same two terms in the other order.
xz :: Proc
xz = Atom (Conj H (Bare (DeltaParam 0 "beta" ⊕ NegDeltaParam 0 "beta")))
       ∥ act (DeltaParam 0 "alpha" ⊕ NegDeltaParam 0 "alpha")

-- | Three two-qubit terms, YI and ZY anticommuting, IY commuting with both.
three :: Proc
three = pauliParamProc "YI" 0 "alpha1"
          ∥ pauliParamProc "ZY" 0 "alpha2"
          ∥ pauliParamProc "IY" 0 "alpha3"

-- | Two commuting terms, XI ∥ IX: every splitting is exact.
commuting :: Proc
commuting = pauliParamProc "XI" 0 "alpha1" ∥ pauliParamProc "IX" 0 "alpha2"

-- | Each example with the highest level emitted.  Two-qubit diagonals are
-- lowered by a Python call per gate, so those examples stop at level 3.
examples :: [(String, Proc, Valuation, Natural)]
examples =
  [ ("zx", zx, M.fromList [("alpha", 5 / 16), ("beta", 11 / 16)], 6)
  , ("xz", xz, M.fromList [("alpha", 5 / 16), ("beta", 11 / 16)], 6)
  , ("three", three, M.fromList [("alpha1", 7 / 16), ("alpha2", 3 / 16), ("alpha3", 9 / 16)], 3)
  , ("commuting", commuting, M.fromList [("alpha1", 7 / 16), ("alpha2", 3 / 16)], 3)
  ]

record :: String -> Proc -> Valuation -> Natural -> Splitting -> IO ()
record name p rho n splitting = do
  qasm <- emit (compileSplitWith splitting rho n p)
  let atoms = case splitting of
        Lie    -> 2 ^ (fromIntegral n :: Int) * length (canonicalSchedule p n)
        Strang -> length (strangSchedule p n)
  BL.putStrLn $ A.encode $ A.object
    [ "name"      A..= name
    , "n"         A..= (fromIntegral n :: Int)
    , "splitting" A..= show splitting
    , "proc"      A..= p
    , "terms"     A..= map Atom (sch p)
    , "valuation" A..= rho
    , "atoms"     A..= atoms
    , "qasm"      A..= qasm
    ]

main :: IO ()
main =
  sequence_
    [ record name p rho n splitting
    | (name, p, rho, top) <- examples
    , n <- [0 .. top]
    , splitting <- [Lie, Strang]
    ]
