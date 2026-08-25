/-
  The FLT n=3 mod-9 archetype as self-contained core Lean 4 (Lean 4.10.0,
  NO mathlib).  Every statement is a decidable finite fact about cubes modulo
  9 and is proved by `decide`.  This certifies:
    * cubes of all residues mod 9 lie in {0,1,8};
    * cubes of unit residues (coprime to 3) lie in {1,8}  (the ±1 fact);
    * the WEAK obstruction: unit cubes never satisfy u+v ≡ w (mod 9)
      => 3 | ABC is forced;
    * it is NOT a kill: the summand-zero regime 0 + 1 ≡ 1 (mod 9) solves,
      so mod 9 does not rule out coprime solutions.
-/

-- Cubes of ALL residues mod 9 lie in {0,1,8}.
theorem cubes_mod_nine :
    (List.range 9).all
      (fun r => (r ^ 3 % 9 == 0) || (r ^ 3 % 9 == 1) || (r ^ 3 % 9 == 8)) = true := by
  decide

-- Cubes of UNIT residues (coprime to 3) mod 9 lie in {1,8}  (the ±1 fact).
theorem unit_cubes_mod_nine :
    ([1, 2, 4, 5, 7, 8].all
      (fun r => (r ^ 3 % 9 == 1) || (r ^ 3 % 9 == 8))) = true := by
  decide

-- WEAK obstruction: among unit cubes (values in {1,8}) the equation
-- u + v ≡ w (mod 9) has NO solution  =>  3 | ABC is forced.
theorem no_all_unit_solution :
    ([1, 8].all (fun u => [1, 8].all (fun v => [1, 8].all (fun w =>
        ! ((u + v) % 9 == w))))) = true := by
  decide

-- NOT a kill: the summand-zero regime A ≡ 0 solves, since 0 + 1 ≡ 1 (mod 9)
-- with 1 = 1^3 a unit cube.  Hence mod 9 only forces 3 | ABC.
theorem single_zero_solution :
    (0 + 1 : Nat) % 9 = (1 : Nat) % 9 := by
  decide
