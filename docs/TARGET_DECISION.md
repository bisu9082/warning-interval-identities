# 타깃 결정 기록 — 2026-12-02

## 결정

**MIMIC-IV credentialing 신청 + RESS 버전 병행 집필.** 타깃 확정은 MIMIC-IV
D0/D1/D2 진단 이후로 보류한다.

## 결정 근거

현재 패키지는 구조적 음성 결과다. "세 벤치마크 중 둘은 이 현상을 표현할 수
없다." 상위 저널은 발표된 결론을 하나도 뒤집지 못하는 음성 결과를 받지 않는다.

적대적 리뷰어가 쓸 한 문장을 막을 재료가 현재 없다:

> The authors present as a limitation what the challenge organizers would
> describe as a deliberate and well-motivated design decision. No published
> conclusion is shown to be affected.

PhysioNet의 4h 절단과 늦은 벌점 상한 −2.0은 의도된 설계다. 조기 경보 대회에서
늦은 예측에 무계 벌점을 주면 점수가 긴 체류 환자 몇 명에게 지배되므로,
설계자들이 그것을 피한 것으로 읽는 것이 공정하다. RESS 급에서는 프로토콜 감사
장르가 인정되어 통과하지만, 그 위에서는 통하지 않는다.

## 상향에 필요한 조각 (정확히 하나)

D0를 만족하는 코호트에서 발표된 비교의 **방향이 뒤집히는 것**을 보이는 것.

- D0 = 사건 이후에도 모니터링이 계속됨 (overshoot 관측 가능)
- C-MAPSS: 사건이 기록의 끝 → D0 실패
- PhysioNet CinC 2019: `t_sepsis + 4h`에서 종료 → D0 실패
- NIST FCD (화재): 만족하지만 n=160 벤치 스케일

MIMIC-IV는 ICU 체류 전체를 담고 sepsis onset에서 끊기지 않는다. 같은 임상
과제를 절단/비절단 두 조건에서 평가해 순위 변화를 보이는 것이 목표다.
선행 문헌(`10.3390/app16062735`)이 이미 PhysioNet과 MIMIC-IV를 한 논문에서
쓰므로 비교 축이 문헌에 존재한다.

성공 시 주장:

> 같은 임상 과제를 절단된 벤치마크와 절단되지 않은 코호트에서 각각 평가하면
> 방법 순위가 달라진다. 벤치마크의 관측 창이 결론을 정한다.

이것은 양성 결과이며, "설계는 합리적이었다"는 반박이 통하지 않는다. 설계의
합리성과, 그 위에서 도출된 순위가 코호트를 바꾸면 유지되지 않는다는 사실은
별개이기 때문이다.

## 가장 큰 위험 — 접근 승인 직후 최우선으로 측정할 것

**MIMIC-IV가 D1을 통과하지 못할 수 있다.**

PhysioNet CinC 2019의 ICU 체류 길이는 `sd_log_scale = 0.480` (전체 20,335명)으로
D1 선별 기준 0.5를 **밑돈다**. MIMIC-IV는 같은 종류의 모집단이므로 비슷할
가능성이 있다.

단, PhysioNet은 체류를 336h에서 상한 처리하여 꼬리를 절단한다. 상한이 없는
MIMIC-IV는 더 무거울 수 있다. 이것이 측정으로만 갈라지는 지점이다.

따라서 **접근 승인 직후 순서**:

1. ICU 체류 길이 분포로 D1 (상한 없는 꼬리가 0.5를 넘는지)
2. D0 확인 (sepsis onset 이후 관측이 실제로 이어지는지, 환자별 headroom 분포)
3. D2 (사망/패혈증이 긴 체류에 몰리는지)
4. 위 셋이 통과한 뒤에만 모델링으로 진입

D1이 실패하면 "이 현상은 화재 특이적"이라는 결론이고, RESS가 맞는 집이다.
그 경우에도 버리는 작업이 아니다. 3개 벤치마크 진단이 4개로 늘어나고,
임상 쪽을 배제한 근거가 추론이 아니라 측정이 된다.

## 병행 집필 방침

RESS 버전 본문을 현재 재료로 쓴다. MIMIC-IV 결과가 들어갈 자리를 독립 섹션으로
두어, 결과가 나오면 섹션 교체로 상위 저널 버전이 되도록 한다. 양쪽 모두에서
유지되는 주장만 다른 섹션에 넣는다.

## 적치 파일

- `physionet_reporting_audit.json` — 조기성 보고 표본 조사 + 공식 효용함수 원문
- `physionet_d0d1.json` — PhysioNet D0/D1 측정
- `cmapss_d1.json`, `cmapss_alt_scales.json` — C-MAPSS D1
- `fire_reference.json`, `fire_scale_revisit.json` — 화재 D1/D2 기준값
- `scc_diagnostic.py` — 분야 무관 D1/D2 진단 함수
