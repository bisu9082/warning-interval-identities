# RESS 버전 신규 인용 검증 로그

검증일 2026-12-05. 대상 11건(초기 목록 8건 + 초안 집필 중 추가 3건).

## 검증 방법

1. **1차**: CrossRef works API 에 DOI 필터로 조회. DOI 해결 여부, 제목, 전체
   저자 목록, 게재지, 권·면, 유형, 출판사를 받아 bib 항목을 그 메타데이터로
   작성했다. 기억으로 작성한 항목은 없다.
2. **2차**: 하중을 받는 항목과 이상 징후가 있는 항목은 출판사 랜딩 페이지를
   별도로 받아 제목·저자·내용을 CrossRef 와 독립적으로 대조했다.
3. **독립 도구 불가**: Scholar Sidekick `verifyCitation` 은 구독 만료로
   사용 불가("You are not subscribed to this API"). 2026-11-14 FSJ 검증 때와
   같은 상태다. 따라서 3차 독립 검증 경로가 없고, 위 2경로로 갈음했다.
   **이 사실을 한계로 기록한다.**

## 결과 요약

| 키 | DOI | DOI 해결 | 제목 일치 | 2차 확인 | 판정 |
|---|---|---|---|---|---|
| saxena2008metrics | 10.1109/phm.2008.4711436 | O | O | | 채택 |
| saxena2009tailored | 10.1109/aero.2009.4839666 | O | O | | 채택 |
| saxena2010offline | 10.36001/ijphm.2010.v1i1.1336 | O | O | O | 채택(주의1) |
| goebel2016metrics | 10.1201/b11580-5 | O | O | | 채택 |
| ramasso2014cmapss | 10.36001/ijphm.2014.v5i2.2236 | O | O | O | 채택(주의1) |
| ress2025alarmfatigue | 10.1016/j.ress.2025.111890 | O | O | | 채택(주의2) |
| ress2025smallrul | 10.1016/j.ress.2025.111852 | O | O | | 채택(주의2) |
| ress2024uqbenchmark | 10.1016/j.ress.2024.110513 | O | O | | 채택(주의2) |
| ress2026mlreliability | 10.1016/j.ress.2026.113144 | O | O | | 채택(주의2) |
| ress2025penalty | 10.1016/j.ress.2024.110666 | O | O | | 채택(주의2) |
| ~~ress2026leakage~~ | 10.1016/j.ress.2026.113819 | O | O | O | **기각** |

허구 DOI 0건. 제목 불일치 0건. 저자 불일치 0건.

## 주의 1 — IJPHM 2건의 게재연도가 CrossRef 와 불일치

CrossRef `published` 필드:

- `10.36001/ijphm.2010.v1i1.1336` → 2021-03-22
- `10.36001/ijphm.2014.v5i2.2236` → 2020-11-01

랜딩 페이지도 같은 날짜를 표시한다. 이는 PHM Society 가 과거 논문에 DOI 를
**소급 등록**한 날짜이고 원 게재일이 아니다.

원 게재연도의 근거:

- DOI 슬러그가 권·호를 담는다. `ijphm.2010.v1i1` = Vol.1 No.1,
  `ijphm.2014.v5i2` = Vol.5 No.2
- Ramasso 초록 첫 문장 "Six years and more than seventy publications later
  this paper looks back..." C-MAPSS 공개가 2008년이므로 2008+6 = 2014
- 해당 분야 표준 인용이 Saxena 2010 / Ramasso 2014 로 통용된다

**조치**: bib 의 `year` 를 2010, 2014 로 쓰고 각 항목에 `note` 로 소급 등록
사실을 기재했다. 투고 후 교정 단계에서 출판사 자동 참고문헌 검증이 CrossRef
날짜와 불일치를 지적할 수 있으므로, **교정 시 이 로그를 근거로 유지할 것.**

## 주의 2 — RESS 5건은 초록 미확인

Elsevier 는 CrossRef 에 초록을 제출하지 않는다. 따라서 이 5건은 제목·저자·
권·면만 확인됐다.

**조치**: 본문에서 **제목이 보증하는 범위를 넘는 구체적 결과를 인용하지
않는다.** 예를 들어 `ress2025alarmfatigue` 는 "경보 피로가 정량화되고 완화
대상으로 다뤄졌다"까지만 쓰고, 그 논문의 수치나 방법은 쓰지 않는다. 현재
초안은 이 규칙을 지킨다.

## 기각 1건 — ress2026leakage

`10.1016/j.ress.2026.113819`, Dagal, "An explainable principal component
analysis and support vector machine framework for safety-attitude risk
classification of aviation maintenance personnel: A leakage-controlled
evaluation", RESS Vol.279.

제목이 "leakage-controlled evaluation" 을 포함하므로 내가 쓴 주장("누출 통제
평가가 명시적 설계 제약으로 쓰인다")을 **문자 그대로는 뒷받침한다.** 그러나
랜딩 페이지 확인 결과:

- 내용은 항공 정비 인력의 **안전태도 위험 분류**(인적요인·직업안전)이고
  ML 평가 방법론 논문이 아니다
- 단독저자, 2026-11-06 게재, 피인용 0

RESS 의 방법론 장르 근거로 제시하기에 약하다. 리뷰어가 "왜 이 논문인가"를
물으면 답이 없다. **본문에서 제거**하고, 해당 역할은
`ress2024uqbenchmark`(Basora et al., Vol.253) + `ress2026mlreliability` 로
대체했다.

참고로 이 논문의 참고문헌 목록에는 모델선택 편향의 정본 문헌이 들어 있다
(Varma & Simon `10.1186/1471-2105-7-91`, Cawley & Talbot
`10.5555/1756006.1859921`, Nadeau & Bengio `10.1023/a:1024068626366`).
누출 기제 자체의 근거가 더 필요해지면 이쪽을 직접 쓰는 편이 낫다. 다만 현재
`kapoor2023leakage` 와 역할이 겹치므로 지금은 추가하지 않는다.

## 부수 수확 — C-MAPSS D0 근거 확보

`ramasso2014cmapss` 랜딩 페이지에서 초록·본문 문장을 확인했다.

> "Among those datasets are five **run-to-failure** C-MAPSS datasets"
>
> "**Run-to-failure** datasets from a turbofan engine simulation model were
> first published by NASA's Prognostics Center of Excellence (PCoE) in 2008."

C-MAPSS 기록이 고장에서 종료된다는 D0 실패 주장의 근거가, 내 측정 기반 추론이
아니라 **해당 벤치마크 공동저자의 동료심사 서술**로 올라갔다. Task #7(C-MAPSS
D0 를 공식 문서로 확정)이 상당 부분 해소됐다. NASA PCoE 원 데이터 설명서까지
받으면 완결되지만, 현 근거만으로도 본문에 쓸 수 있다.

## 미해결

- Scholar Sidekick 구독 만료로 3차 독립 검증 경로 없음
- RESS 5건 초록 미확인(위 조치로 관리)
- PHM08 점수 함수의 이상치 지배 비판이 선행 발표돼 있는지 여부 미확인.
  CrossRef 질의 2회 모두 노이즈 반환. PHM Society 회의록 색인이 얕아
  이 경로로는 안 잡힌다. **투고 전 해소 항목으로 유지.**

---

## 보강분 검증 (2026-12-05, 2차)

참고문헌이 43건으로 Ku 기준(60건 이상)에 미달해 패널이 보강 여부를 심의했다.
**패딩하지 않고 근거 공백 세 곳에 한정해 13건을 추가**하기로 합의했다.
기준: "그 인용이 없으면 어떤 문장이 근거를 잃는가"에 답이 있을 때만 투입.

### 공백별 배치

| 공백 | 위치 | 추가 |
|---|---|---|
| 예지정비 지표·UQ 가 성숙한 분야 | Intro | `ress2026uqreview`(리뷰), `ress2026uqcalib`, `ress2024uqfusion`, `ress2025uqmissing` |
| 운영 함대에는 참 잔여시간이 없다 | Discussion §전이 | `ress2023drlmaint`, `ress2027stochmaint`, `ress2022alarmmaint` |
| 경보 부담이 비용이다 | 규약 5항 | `ress2026operatoralarm`, `ress2026alarmevents` |
| 절단·경합위험을 단일 추정량에서 | §tolerance | `ress2027censoring`, `ress2021competing`, `ress2024competingres`, `ress2024residlife` |

### 검증

전 13건을 CrossRef works API 로 조회해 **저자 전체 목록·권·면·연도**를 받아
bib 항목을 그 메타데이터로 작성했다. 기억으로 작성한 항목은 없다. 전건 RESS
(ISSN 0951-8320) 게재물이다.

- DOI 해결 13/13, 제목 일치 13/13
- 컴파일 후 PDF 참고문헌 목록에 13건 전원 등재 확인
- DOI 없는 항목 0건

**한계(1차와 동일)**: Elsevier 는 CrossRef 에 초록을 제출하지 않는다. 13건은
제목·저자·권·면만 확인됐으므로 **제목이 보증하는 범위를 넘는 구체적 결과를
인용하지 않는다.** 본문은 이 규칙을 지킨다(예: `ress2026uqreview` 는 "그 주제가
리뷰되었다"까지만, 리뷰의 결론은 인용하지 않음).

### 최종 상태

- 참고문헌 **56건** (43 + 13), 전건 DOI 보유
- Ku 기준 60건에는 **4건 미달**. 추가 4건을 넣으면 그 문장들이 근거를 잃지
  않으므로 패딩이 된다고 판단해 넣지 않았다. 리뷰어가 문헌 부족을 지적하면
  그때 해당 지적에 맞춰 보강한다.
