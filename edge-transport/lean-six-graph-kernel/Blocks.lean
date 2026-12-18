import Basic
namespace SixDistance
set_option maxHeartbeats 10000000
set_option maxRecDepth 100000
def proofRow (f p : Nat → Int) (e : Array Int) (ss : List Nat) (l u : Int) : Prop :=
  ss.all (checkVertex f p e) = true ∧
  (ss.map (dualRow f e)).sum = l ∧ (ss.map (primalRow p e)).sum = u

theorem rowAppend (f p : Nat → Int) (e : Array Int) (a b : List Nat)
    (l u l' u' : Int) (ha : proofRow f p e a l u) (hb : proofRow f p e b l' u') :
    proofRow f p e (a++b) (l+l') (u+u') := by
  have hs (xs ys : List Int) : (xs++ys).sum = xs.sum+ys.sum := by
    induction xs with
    | nil => simp
    | cons x xs ih => simp only [List.cons_append, List.sum_cons, ih]; omega
  obtain ⟨h₁,h₂,h₃⟩ := ha
  obtain ⟨h₄,h₅,h₆⟩ := hb
  simp [proofRow, h₁,h₂,h₃,h₄,h₅,h₆,hs]

def block (j : Nat) : List Nat := (List.range 36).map (fun i => 36*j+i)
theorem b0_0 : proofRow flow0 potential0 e0 (block 0) (18769037742451539) (1998366943906532033274) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_1 : proofRow flow0 potential0 e0 (block 1) (-5083934417536694) (1213919020138719448249) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_2 : proofRow flow0 potential0 e0 (block 2) (997825575089495744) (3395755456106978565486) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_3 : proofRow flow0 potential0 e0 (block 3) (-36021397520441434) (3941054307777230022385) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_4 : proofRow flow0 potential0 e0 (block 4) (13318213195315495) (3768476004686949246421) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_5 : proofRow flow0 potential0 e0 (block 5) (4971512368702885) (3388586108939485769489) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_6 : proofRow flow0 potential0 e0 (block 6) (2000106899075269292) (6292304766549026761653) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_7 : proofRow flow0 potential0 e0 (block 7) (-72450728631792392) (5033808329503867172907) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_8 : proofRow flow0 potential0 e0 (block 8) (547974501702946) (5261177451176945012347) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_9 : proofRow flow0 potential0 e0 (block 9) (848688218102866) (4243539985330280055195) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_10 : proofRow flow0 potential0 e0 (block 10) (1999700995548880089) (8889442409733073019310) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_11 : proofRow flow0 potential0 e0 (block 11) (2001969692642608717) (4677537389173732543414) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_12 : proofRow flow0 potential0 e0 (block 12) (-6267333451233009) (3635926086349151413476) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_13 : proofRow flow0 potential0 e0 (block 13) (-33652872210262272) (4203162824252189596691) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_14 : proofRow flow0 potential0 e0 (block 14) (-430254258664573) (8093919160621734388016) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_15 : proofRow flow0 potential0 e0 (block 15) (1816035230293562803) (4725043284564015175718) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_16 : proofRow flow0 potential0 e0 (block 16) (2004947629841429664) (2017435090915584036170) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_17 : proofRow flow0 potential0 e0 (block 17) (32149258398468427) (4590163465230963141011) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_18 : proofRow flow0 potential0 e0 (block 18) (0) (7456956012668398642713) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_19 : proofRow flow0 potential0 e0 (block 19) (3442245947842174777) (8689976864600021409026) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_20 : proofRow flow0 potential0 e0 (block 20) (1999116599703512409) (3489934363178713983116) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_21 : proofRow flow0 potential0 e0 (block 21) (376171475604221) (8835183533842410461592) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_22 : proofRow flow0 potential0 e0 (block 22) (0) (4552841255708640180911) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_23 : proofRow flow0 potential0 e0 (block 23) (-190080516110722) (1595190695641133247565) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_24 : proofRow flow0 potential0 e0 (block 24) (1997875011301169213) (4897385222645287551482) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_25 : proofRow flow0 potential0 e0 (block 25) (313245968329927426) (7460380217358940999585) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_26 : proofRow flow0 potential0 e0 (block 26) (-238132443054012) (2264112363622633575307) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_27 : proofRow flow0 potential0 e0 (block 27) (0) (982033491022061346418) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_28 : proofRow flow0 potential0 e0 (block 28) (1001674815687895715) (8816585331361602981835) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_29 : proofRow flow0 potential0 e0 (block 29) (3944754283495131272) (12133281132008230064401) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_30 : proofRow flow0 potential0 e0 (block 30) (-203075008803093) (4719517161526224192218) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_31 : proofRow flow0 potential0 e0 (block 31) (0) (1057132266133823887704) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_32 : proofRow flow0 potential0 e0 (block 32) (-2909990780041944) (7748741575372929425464) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_33 : proofRow flow0 potential0 e0 (block 33) (4997776385856677699) (9528304608507844678374) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_34 : proofRow flow0 potential0 e0 (block 34) (999566392925781244) (4138539033036510526955) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_35 : proofRow flow0 potential0 e0 (block 35) (0) (1710148320450847479670) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_36 : proofRow flow0 potential0 e0 (block 36) (2905410161145118) (4364445873399070690719) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_37 : proofRow flow0 potential0 e0 (block 37) (-973509999512368) (2745240674358342286911) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_38 : proofRow flow0 potential0 e0 (block 38) (2999378370614498673) (5432134480973025518817) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_39 : proofRow flow0 potential0 e0 (block 39) (0) (3198026308710235543392) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_40 : proofRow flow0 potential0 e0 (block 40) (972955224332784) (4174513038598888083994) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_41 : proofRow flow0 potential0 e0 (block 41) (-403088611922576) (2270517791212230829238) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_42 : proofRow flow0 potential0 e0 (block 42) (2259366115638215759) (6713781297460320406247) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_43 : proofRow flow0 potential0 e0 (block 43) (0) (4752876692054576572622) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_44 : proofRow flow0 potential0 e0 (block 44) (35580390110257600) (1930981191431165191832) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_45 : proofRow flow0 potential0 e0 (block 45) (189998460789946) (1273453276393318345269) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_46 : proofRow flow0 potential0 e0 (block 46) (1999622223461951184) (3506857325040370931780) := by
  constructor
  · decide
  · constructor <;> decide
theorem b0_47 : proofRow flow0 potential0 e0 (block 47) (35139523963053116) (4582737349505955924135) := by
  constructor
  · decide
  · constructor <;> decide
def blocks0 := ((((((((((block 0)++(((block 1)++(block 2)))))++(((block 3)++(((block 4)++(block 5)))))))++(((((block 6)++(((block 7)++(block 8)))))++(((block 9)++(((block 10)++(block 11)))))))))++(((((((block 12)++(((block 13)++(block 14)))))++(((block 15)++(((block 16)++(block 17)))))))++(((((block 18)++(((block 19)++(block 20)))))++(((block 21)++(((block 22)++(block 23)))))))))))++(((((((((block 24)++(((block 25)++(block 26)))))++(((block 27)++(((block 28)++(block 29)))))))++(((((block 30)++(((block 31)++(block 32)))))++(((block 33)++(((block 34)++(block 35)))))))))++(((((((block 36)++(((block 37)++(block 38)))))++(((block 39)++(((block 40)++(block 41)))))))++(((((block 42)++(((block 43)++(block 44)))))++(((block 45)++(((block 46)++(block 47))))))))))))
theorem covers0 : blocks0 = sites := by decide
theorem entire0 : proofRow flow0 potential0 e0 blocks0 (36762152873318733534) (224391426832780212360504) :=
  (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ b0_0 (rowAppend _ _ _ _ _ _ _ _ _ b0_1 b0_2)) (rowAppend _ _ _ _ _ _ _ _ _ b0_3 (rowAppend _ _ _ _ _ _ _ _ _ b0_4 b0_5))) (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ b0_6 (rowAppend _ _ _ _ _ _ _ _ _ b0_7 b0_8)) (rowAppend _ _ _ _ _ _ _ _ _ b0_9 (rowAppend _ _ _ _ _ _ _ _ _ b0_10 b0_11)))) (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ b0_12 (rowAppend _ _ _ _ _ _ _ _ _ b0_13 b0_14)) (rowAppend _ _ _ _ _ _ _ _ _ b0_15 (rowAppend _ _ _ _ _ _ _ _ _ b0_16 b0_17))) (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ b0_18 (rowAppend _ _ _ _ _ _ _ _ _ b0_19 b0_20)) (rowAppend _ _ _ _ _ _ _ _ _ b0_21 (rowAppend _ _ _ _ _ _ _ _ _ b0_22 b0_23))))) (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ b0_24 (rowAppend _ _ _ _ _ _ _ _ _ b0_25 b0_26)) (rowAppend _ _ _ _ _ _ _ _ _ b0_27 (rowAppend _ _ _ _ _ _ _ _ _ b0_28 b0_29))) (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ b0_30 (rowAppend _ _ _ _ _ _ _ _ _ b0_31 b0_32)) (rowAppend _ _ _ _ _ _ _ _ _ b0_33 (rowAppend _ _ _ _ _ _ _ _ _ b0_34 b0_35)))) (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ b0_36 (rowAppend _ _ _ _ _ _ _ _ _ b0_37 b0_38)) (rowAppend _ _ _ _ _ _ _ _ _ b0_39 (rowAppend _ _ _ _ _ _ _ _ _ b0_40 b0_41))) (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ b0_42 (rowAppend _ _ _ _ _ _ _ _ _ b0_43 b0_44)) (rowAppend _ _ _ _ _ _ _ _ _ b0_45 (rowAppend _ _ _ _ _ _ _ _ _ b0_46 b0_47))))))
theorem checked0 : proofRow flow0 potential0 e0 sites (36762152873318733534) (224391426832780212360504) := by
  simpa only [covers0] using entire0
#print axioms checked0
theorem margins0 :
  100000*(sites.map (dualRow flow0 e0)).sum > 709*den 3 ∧
  100*(sites.map (primalRow potential0 e0)).sum < 4329*den 3 := by
  rw [checked0.2.1, checked0.2.2]
  decide
#print axioms margins0
theorem b1_0 : proofRow flow1 potential1 e1 (block 0) (680817275299006300) (776539159907163529682) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_1 : proofRow flow1 potential1 e1 (block 1) (-294009595063783914) (583450554313913930268) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_2 : proofRow flow1 potential1 e1 (block 2) (-7908716970320736) (933192601266932097424) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_3 : proofRow flow1 potential1 e1 (block 3) (346707112396367011) (1201629589150719070246) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_4 : proofRow flow1 potential1 e1 (block 4) (716063487176206702) (1414164945929607322194) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_5 : proofRow flow1 potential1 e1 (block 5) (-313221418120169026) (1801965364467294576014) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_6 : proofRow flow1 potential1 e1 (block 6) (1094054323209582184) (1786779067738766795459) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_7 : proofRow flow1 potential1 e1 (block 7) (437827265490936902) (1715372371731407608051) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_8 : proofRow flow1 potential1 e1 (block 8) (148748605768047027) (894905187109386256384) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_9 : proofRow flow1 potential1 e1 (block 9) (-942464812709531975) (3194194659008181565387) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_10 : proofRow flow1 potential1 e1 (block 10) (1493768608144638697) (2350381091378973405077) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_11 : proofRow flow1 potential1 e1 (block 11) (14556088906890030) (1292115461448063788108) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_12 : proofRow flow1 potential1 e1 (block 12) (771686133109535965) (603735640640636455993) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_13 : proofRow flow1 potential1 e1 (block 13) (619515127380466990) (2163609137245427881468) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_14 : proofRow flow1 potential1 e1 (block 14) (-694418949336) (2881369796443767598903) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_15 : proofRow flow1 potential1 e1 (block 15) (304269734057248364) (1137948426751630342649) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_16 : proofRow flow1 potential1 e1 (block 16) (750140395766260495) (1879188437593609854423) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_17 : proofRow flow1 potential1 e1 (block 17) (846282775496436057) (3240623030636835290754) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_18 : proofRow flow1 potential1 e1 (block 18) (0) (3338627136996375107869) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_19 : proofRow flow1 potential1 e1 (block 19) (330819024126997710) (2681127722042346190262) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_20 : proofRow flow1 potential1 e1 (block 20) (760805441580926433) (2202089330666276392355) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_21 : proofRow flow1 potential1 e1 (block 21) (-375130623411) (2093125659045001627996) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_22 : proofRow flow1 potential1 e1 (block 22) (0) (1749874118979609770446) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_23 : proofRow flow1 potential1 e1 (block 23) (-142652173370082) (818939163158009968880) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_24 : proofRow flow1 potential1 e1 (block 24) (-139499653926337233) (2068151833532139902731) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_25 : proofRow flow1 potential1 e1 (block 25) (-5681591827118580) (1607066940645071344359) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_26 : proofRow flow1 potential1 e1 (block 26) (960548330950028) (726589696712876012410) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_27 : proofRow flow1 potential1 e1 (block 27) (0) (488335537138175913052) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_28 : proofRow flow1 potential1 e1 (block 28) (337392140187018232) (2498041332184555069580) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_29 : proofRow flow1 potential1 e1 (block 29) (6260379042496198) (2025615116499974598468) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_30 : proofRow flow1 potential1 e1 (block 30) (-306181255338165) (1550883888528807611311) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_31 : proofRow flow1 potential1 e1 (block 31) (0) (404359637757714946857) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_32 : proofRow flow1 potential1 e1 (block 32) (-968839274890824444) (2239471572993458197790) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_33 : proofRow flow1 potential1 e1 (block 33) (-1553292647007387206) (1626951652731081881958) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_34 : proofRow flow1 potential1 e1 (block 34) (381481868537377831) (2019575678389020921861) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_35 : proofRow flow1 potential1 e1 (block 35) (0) (559878167763930671451) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_36 : proofRow flow1 potential1 e1 (block 36) (-16016351283284362) (1441372394549232695371) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_37 : proofRow flow1 potential1 e1 (block 37) (2669823638466396) (1095452809822735767580) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_38 : proofRow flow1 potential1 e1 (block 38) (-136989475368399515) (2592086630085838149912) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_39 : proofRow flow1 potential1 e1 (block 39) (0) (812453352086404400337) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_40 : proofRow flow1 potential1 e1 (block 40) (1460134612248444) (1944342200069903154934) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_41 : proofRow flow1 potential1 e1 (block 41) (-605027486891024) (690147565043899824239) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_42 : proofRow flow1 potential1 e1 (block 42) (346843937277964746) (2270168786184973699704) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_43 : proofRow flow1 potential1 e1 (block 43) (0) (1472846865329594315953) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_44 : proofRow flow1 potential1 e1 (block 44) (-54612315487376100) (982212907289576303775) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_45 : proofRow flow1 potential1 e1 (block 45) (-30500428824) (733986975960129326535) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_46 : proofRow flow1 potential1 e1 (block 46) (-1258604505617079164) (934757578654597666628) := by
  constructor
  · decide
  · constructor <;> decide
theorem b1_47 : proofRow flow1 potential1 e1 (block 47) (399141939647218051) (1239344055506182319973) := by
  constructor
  · decide
  · constructor <;> decide
def blocks1 := ((((((((((block 0)++(((block 1)++(block 2)))))++(((block 3)++(((block 4)++(block 5)))))))++(((((block 6)++(((block 7)++(block 8)))))++(((block 9)++(((block 10)++(block 11)))))))))++(((((((block 12)++(((block 13)++(block 14)))))++(((block 15)++(((block 16)++(block 17)))))))++(((((block 18)++(((block 19)++(block 20)))))++(((block 21)++(((block 22)++(block 23)))))))))))++(((((((((block 24)++(((block 25)++(block 26)))))++(((block 27)++(((block 28)++(block 29)))))))++(((((block 30)++(((block 31)++(block 32)))))++(((block 33)++(((block 34)++(block 35)))))))))++(((((((block 36)++(((block 37)++(block 38)))))++(((block 39)++(((block 40)++(block 41)))))))++(((((block 42)++(((block 43)++(block 44)))))++(((block 45)++(((block 46)++(block 47))))))))))))
theorem covers1 : blocks1 = sites := by decide
theorem entire1 : proofRow flow1 potential1 e1 blocks1 (5100076849946073696) (76759040829109811123061) :=
  (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ b1_0 (rowAppend _ _ _ _ _ _ _ _ _ b1_1 b1_2)) (rowAppend _ _ _ _ _ _ _ _ _ b1_3 (rowAppend _ _ _ _ _ _ _ _ _ b1_4 b1_5))) (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ b1_6 (rowAppend _ _ _ _ _ _ _ _ _ b1_7 b1_8)) (rowAppend _ _ _ _ _ _ _ _ _ b1_9 (rowAppend _ _ _ _ _ _ _ _ _ b1_10 b1_11)))) (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ b1_12 (rowAppend _ _ _ _ _ _ _ _ _ b1_13 b1_14)) (rowAppend _ _ _ _ _ _ _ _ _ b1_15 (rowAppend _ _ _ _ _ _ _ _ _ b1_16 b1_17))) (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ b1_18 (rowAppend _ _ _ _ _ _ _ _ _ b1_19 b1_20)) (rowAppend _ _ _ _ _ _ _ _ _ b1_21 (rowAppend _ _ _ _ _ _ _ _ _ b1_22 b1_23))))) (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ b1_24 (rowAppend _ _ _ _ _ _ _ _ _ b1_25 b1_26)) (rowAppend _ _ _ _ _ _ _ _ _ b1_27 (rowAppend _ _ _ _ _ _ _ _ _ b1_28 b1_29))) (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ b1_30 (rowAppend _ _ _ _ _ _ _ _ _ b1_31 b1_32)) (rowAppend _ _ _ _ _ _ _ _ _ b1_33 (rowAppend _ _ _ _ _ _ _ _ _ b1_34 b1_35)))) (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ b1_36 (rowAppend _ _ _ _ _ _ _ _ _ b1_37 b1_38)) (rowAppend _ _ _ _ _ _ _ _ _ b1_39 (rowAppend _ _ _ _ _ _ _ _ _ b1_40 b1_41))) (rowAppend _ _ _ _ _ _ _ _ _ (rowAppend _ _ _ _ _ _ _ _ _ b1_42 (rowAppend _ _ _ _ _ _ _ _ _ b1_43 b1_44)) (rowAppend _ _ _ _ _ _ _ _ _ b1_45 (rowAppend _ _ _ _ _ _ _ _ _ b1_46 b1_47))))))
theorem checked1 : proofRow flow1 potential1 e1 sites (5100076849946073696) (76759040829109811123061) := by
  simpa only [covers1] using entire1
#print axioms checked1
theorem margins1 :
  1000000*(sites.map (dualRow flow1 e1)).sum > 1475*den 2 ∧
  100*(sites.map (primalRow potential1 e1)).sum < 2222*den 2 := by
  rw [checked1.2.1, checked1.2.2]
  decide
#print axioms margins1
end SixDistance
