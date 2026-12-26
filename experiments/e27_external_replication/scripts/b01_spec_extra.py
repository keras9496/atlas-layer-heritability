# e27 b01: 형식이 다른 세 파일의 열 대응 (b01_munge_qc.py가 읽어 들인다).
#  X11 대장암(UKB 제외판): rsID·β·SE가 있고 N 열이 없다 → N = 표의 환자·대조 수에서 낸 유효 표본 수.
#  X16 OCD(daner): OR와 SE → Z = log OR / SE, N = 2 × Neff_half (e13 n01의 양극성장애와 같은 규칙), FRQ = 대조군의 빈도.
#  X21 전신경화증: A2가 '?'다. rsID로 1000G의 대립유전자 쌍을 찾아 A2를 채운다(A1이 쌍의 한쪽이거나 그 상보 염기일 때만; A/T·C/G 쌍은 가닥을 정할 수 없어 뺀다).
#      SE가 없어 Z = sign(log OR) × Φ⁻¹(1 − P/2) (고정 효과의 P와 OR), N = 표의 환자·대조 수에서 낸 유효 표본 수. 파일의 N 열은 연구의 수다.
def _fix_a2(M):
    b = pd.concat([pd.read_csv(BL/"plink_files"/f"1000G.EUR.hg38.{c}.bim", sep="\t", header=None, usecols=[1, 4, 5], names=["rs", "B1", "B2"]) for c in range(1, 23)]).drop_duplicates("rs")
    n0 = len(M); M = M.merge(b, on="rs"); pal = (M.B1 + M.B2).isin(["AT", "TA", "CG", "GC"]); c1 = M.B1.map(COMP); c2 = M.B2.map(COMP)
    oa = np.where(M.ea == M.B1, M.B2, np.where(M.ea == M.B2, M.B1, np.where(M.ea == c1, c2, np.where(M.ea == c2, c1, "N")))); M["oa"] = oa; keep = ~pal & (M.oa != "N")
    P(f"  [A2 채우기] {n0:,}행 가운데 1000G에 있는 것 {len(M):,}행; A/T·C/G 쌍 {int(pal.sum()):,}행과 A1이 쌍에 없는 {int((M.oa == 'N').sum()):,}행을 뺀다 → {int(keep.sum()):,}행 (가닥을 뒤집어 맞춘 것 {int((keep & (M.ea != M.B1) & (M.ea != M.B2)).sum()):,}행)")
    return M[keep].drop(columns=["B1", "B2"])
SPEC["X11"] = dict(sep="\t", rs="variant_id", ea="effect_allele", oa="other_allele", b="beta", se="standard_error", p="p_value", kind="beta", fixn=True)
SPEC["X16"] = dict(sep="\t", rs="SNP", ea="A1", oa="A2", b="OR", se="SE", p="P", frq="FRQ_U_988884", n="Neff_half", kind="or_se", nmul=2)
SPEC["X21"] = dict(sep=r"\s+", rs="SNP", ea="A1", oa="A2", b="OR", p="P", kind="or_p", fixn=True, pre=_fix_a2)
