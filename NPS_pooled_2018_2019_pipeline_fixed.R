################################################################################
# 비소세포폐암(NSCLC) 수도권 원정진료 & 단기임상성과 분석
# 2018 + 2019 HIRA-NPS 풀링(반복 단면조사) 파이프라인  [수정판]
#
# 원본 대비 핵심 수정(FIX) 요약 -- 코호트 규모가 과소(≈400) 되던 원인 교정
#  FIX-1) 코호트 씨앗을 '주상병 C34'에서 '주상병 또는 부상병 C34(+T40 부상병)'로 확장
#  FIX-2) 치료(수술/항암) 탐지를 'C34 주상병 청구서'가 아니라
#         'C34 환자의 모든 명세서'에서 하도록 변경
#         → 항암방문이 Z51.1 주상병 + C34 부상병으로 코딩된 케이스를 놓치지 않음
#  FIX-3) 등록창(enrollment)·washout 을 파라미터화하여 설계 정책을 명시적으로 선택
#  FIX-4) 원정진료 거주지 대용을 '1~3월 병원(31)'에서
#         '연중 의원(41)+보건기관 외래'로 교정하고 결측 최소화, 다단계 지표 산출
#
# [주의] RECU_CL_CD(종별) 코드체계는 보유 ykiho 파일에서 반드시 확인할 것.
#        표준: 11 상급종합 / 21 종합병원 / 31 병원 / 41 의원 / 71 보건소 ...
################################################################################
library(data.table); library(bit64); library(dplyr); library(lubridate)

NA_TOKENS <- c("", "$", "*****", "U***", "NA")
clean_na <- function(dt, cols) {
  for (cl in cols) if (cl %in% names(dt)) dt[get(cl) %in% NA_TOKENS, (cl) := NA]
  dt
}
NCORE <- max(1, parallel::detectCores() - 1)
metro_sido <- c("11","31","22")   # 서울/경기/인천

## ---------------------------------------------------------------------------
## [설계 파라미터] 여기서 코호트 정책을 명시적으로 선택한다 (FIX-3)
##  - ENROLL_MODE = "apr_sep" : 원본 설계(4~9월 등록). 가장 보수적, N 최소.
##  - ENROLL_MODE = "jan_sep" : 1~9월 등록(최소 3개월 관찰 보장). N 증가.
##  - ENROLL_MODE = "full"    : 연중 첫 치료를 index 로. 유병 포함, N 최대.
##  - APPLY_WASHOUT           : 1~3월 C34 이력자 제외(신환 근사). FALSE면 유병 포함.
##  - REQUIRE_TREATMENT       : TRUE면 수술/항암 받은 환자만(조기/진행 군 정의에 필요).
##                              FALSE면 'C34 환자 전체'(≈2000 규모) 코호트.
## ---------------------------------------------------------------------------
ENROLL_MODE       <- "jan_sep"   # 권장 시작점: 원인1·2 교정 + 등록창 완화
APPLY_WASHOUT     <- TRUE
REQUIRE_TREATMENT <- TRUE

safe_fread <- function(path, wanted_cols, ...) {
  hdr <- names(fread(path, nrows = 0))
  match_idx    <- match(toupper(wanted_cols), toupper(hdr))
  found_wanted <- wanted_cols[!is.na(match_idx)]
  found_actual <- hdr[match_idx[!is.na(match_idx)]]
  missing      <- wanted_cols[is.na(match_idx)]
  if (length(missing) > 0)
    message(sprintf("[알림] %s 에 다음 컬럼이 없어 NA로 채웁니다: %s",
                    basename(path), paste(missing, collapse=", ")))
  dt <- fread(path, select = found_actual, ...)
  if (length(found_actual) > 0) setnames(dt, found_actual, found_wanted)
  for (m in missing) dt[, (m) := NA]
  dt
}

## ---------------------------------------------------------------------------
## 0. 코드 사전
## ---------------------------------------------------------------------------
pneumonectomy_codes   <- sprintf("O13%02d", 11:16)
lobectomy_codes       <- sprintf("O13%02d", 41:45)
sublobectomy_codes    <- sprintf("O14%02d", 1:32)
exploratory_excl_code <- "O1360"
lung_resection_codes  <- c(pneumonectomy_codes, lobectomy_codes, sublobectomy_codes)

surgery_type <- function(code) {
  fifelse(code %in% pneumonectomy_codes, "pneumonectomy",
  fifelse(code %in% lobectomy_codes,     "lobectomy",
  fifelse(code %in% sublobectomy_codes,  "sublobectomy", NA_character_)))
}

chemo_cyto_gnl <- c(
  "134530","134533","134534","123730","123731","123732","123733","123734","123735",
  "207830","207831","207832","207833","207835","503701",
  "148340","148341","148342","148344","148346","148348","148349","148350","148351",
  "164930","164931","164932",
  "481203","481230","481231","481232","481233","481234","481235","481239",
  "248230","248231","157102","157131","157132","177430","177431","177433","177435")
targeted_gnl <- c("453001","477401","477402","477403","626101","626102","626103",
                  "652501","652502","617501","617502","634401","656201",
                  "663101","663102","645401","645402","554330","554331")
immuno_gnl   <- c("639001","638401","638402","657701")
sclc_predominant_gnl <- c("157102","157131","157132")

T200_cols <- c("MID","JID","INSUP_TP_CD","SEX_TP_CD","AGG","YID","MAIN_SICK","SUB_SICK",
               "RECU_FR_DD","RECU_TO_DD","RVD_RPE_TAMT_AMT","SOPR_YN","DGRSLT_TP_CD")
T300_cols <- c("MID","LN_NO","CZ_ITEM_CD","DIV_TY_CD","DIV_CD",
               "TOT_INJC_DDCNT_EXEC_FQ","AMT","GNL_CD","ATC_CD")
T400_cols <- c("MID","SICK_CD")
T530_cols <- c("MID","LN_NO","TOT_INJC_DDCNT_EXEC_FQ","AMT","GNL_CD","ATC_CD")

## ---------------------------------------------------------------------------
## 1. build_year_cohort(year)
## ---------------------------------------------------------------------------
build_year_cohort <- function(year) {

  cat("\n=====================", year, "년 처리 시작 =====================\n")
  lookback_start <- ymd(paste0(year,"0101")); lookback_end <- ymd(paste0(year,"0331"))
  ## FIX-3: 등록창을 파라미터로
  enroll_start <- switch(ENROLL_MODE,
                         apr_sep = ymd(paste0(year,"0401")),
                         jan_sep = ymd(paste0(year,"0101")),
                         full    = ymd(paste0(year,"0101")))
  enroll_end   <- switch(ENROLL_MODE,
                         apr_sep = ymd(paste0(year,"0930")),
                         jan_sep = ymd(paste0(year,"0930")),
                         full    = ymd(paste0(year,"1231")))
  followup_end <- ymd(paste0(year,"1231"))

  ## 캐시는 원본 스키마와 달라졌으므로 파일명을 분리(_v2)해 재파싱 강제
  cache_file <- sprintf("cache_raw_v2_%d.rds", year)

  if (file.exists(cache_file)) {
    cat(year, "- 캐시 발견:", cache_file, "\n")
    cached <- readRDS(cache_file)
    T20 <- cached$T20; T40 <- cached$T40
    T30_lc <- cached$T30_lc; T53_lc <- cached$T53_lc
    lc <- cached$lc
    rm(cached)

  } else {
    ## --- (A) T200, T400 전량 로드 ------------------------------------------
    T200_list <- vector("list", 12); T400_list <- vector("list", 12)
    for (i in 1:12) {
      T200_list[[i]] <- safe_fread(sprintf("sampling_nps_200_%d%02d.txt", year, i),
                                   T200_cols, nThread = NCORE)
      T400_list[[i]] <- safe_fread(sprintf("sampling_nps_400_%d%02d.txt", year, i),
                                   T400_cols, nThread = NCORE)
    }
    T20 <- rbindlist(T200_list, fill = TRUE); rm(T200_list)
    T40 <- rbindlist(T400_list, fill = TRUE); rm(T400_list)
    gc()

    T20[, RECU_FR_DD := ymd(RECU_FR_DD)]
    clean_na(T20, c("MAIN_SICK","SUB_SICK"))
    clean_na(T40, "SICK_CD")

    ## --- (B) C34 '환자(JID)' 풀 확정 --------------------------------------
    ## FIX-1: 주상병 OR 부상병(T20 SUB_SICK) OR T40 상병내역의 C34
    c34_claims_t20 <- T20[substr(MAIN_SICK,1,3)=="C34" | substr(SUB_SICK,1,3)=="C34"]
    c34_mid_t40    <- T40[substr(SICK_CD,1,3)=="C34", unique(MID)]
    c34_jid <- unique(c(c34_claims_t20$JID,
                        T20[MID %in% c34_mid_t40, JID]))
    cat(year, "- C34 환자(JID) 수 [주+부상병]:", length(c34_jid),
        " (참고: 주상병만 =", uniqueN(T20[substr(MAIN_SICK,1,3)=="C34", JID]), ")\n")

    ## lc: 이후 look-back/이력 판정에 쓰는 'C34 청구' (주+부상병 기준으로 확장)
    lc <- T20[JID %in% c34_jid &
              (substr(MAIN_SICK,1,3)=="C34" | substr(SUB_SICK,1,3)=="C34" |
               MID %in% c34_mid_t40)]

    ## FIX-2: 치료 탐지 대상 MID = 'C34 환자의 모든 명세서'
    ##  (항암/수술이 어느 상병 청구서에 있든 잡기 위함)
    target_MID <- unique(T20[JID %in% c34_jid, MID])

    ## --- (C) T300, T530: 월별 즉시 필터링 ----------------------------------
    T300_list <- vector("list", 12); T530_list <- vector("list", 12)
    for (i in 1:12) {
      t0 <- Sys.time()
      T300_temp <- safe_fread(sprintf("sampling_nps_300_%d%02d.txt", year, i),
                              T300_cols, nThread = NCORE)
      T300_list[[i]] <- T300_temp[MID %in% target_MID]; rm(T300_temp)

      T530_temp <- safe_fread(sprintf("sampling_nps_530_%d%02d.txt", year, i),
                              T530_cols, nThread = NCORE)
      T530_list[[i]] <- T530_temp[MID %in% target_MID]; rm(T530_temp)
      gc()
      cat(year, "-", i, "월 처리 완료 (", round(as.numeric(Sys.time()-t0, units="secs"),1), "초)\n")
    }
    T30_lc <- rbindlist(T300_list, fill = TRUE); rm(T300_list)
    T53_lc <- rbindlist(T530_list, fill = TRUE); rm(T530_list)
    gc()
    clean_na(T30_lc, c("GNL_CD","ATC_CD")); clean_na(T53_lc, c("GNL_CD","ATC_CD"))
    cat(year, "- T300 필터후:", nrow(T30_lc), "행 | T530 필터후:", nrow(T53_lc), "행\n")

    saveRDS(list(T20=T20, T40=T40, T30_lc=T30_lc, T53_lc=T53_lc, lc=lc), cache_file)
    cat(year, "- 캐시 저장 완료:", cache_file, "\n")
  }

  ## --- (D) 수술 여부 판정 ----------------------------------------------------
  T30_lc[, `:=`(
    is_surgery = DIV_TY_CD == "1" & DIV_CD %in% lung_resection_codes,
    surg_type  = surgery_type(DIV_CD)
  )]
  surgery_claims <- merge(T30_lc[is_surgery == TRUE], T20[,.(MID,JID,RECU_FR_DD)], by="MID")
  early <- surgery_claims[, .(index_date = min(RECU_FR_DD),
                              surg_type = surg_type[which.min(RECU_FR_DD)]),
                          by = JID][, group := "early"]

  ## --- (E) 항암치료 여부 판정 -----------------------------------------------
  mark_drug <- function(dt) {
    dt[, `:=`(chemo    = substr(GNL_CD,1,6) %in% chemo_cyto_gnl,
              targeted = substr(GNL_CD,1,6) %in% targeted_gnl,
              immuno   = substr(GNL_CD,1,6) %in% immuno_gnl)]
    dt
  }
  T53_lc <- mark_drug(T53_lc)
  T30_lc <- mark_drug(T30_lc)

  drug_claims <- rbind(T53_lc[chemo|targeted|immuno, .(MID,chemo,targeted,immuno)],
                       T30_lc[chemo|targeted|immuno, .(MID,chemo,targeted,immuno)])
  drug_claims <- merge(drug_claims, T20[,.(MID,JID,RECU_FR_DD)], by="MID")
  drug_claims <- drug_claims[!JID %in% early$JID]
  adv <- drug_claims[, .(index_date = min(RECU_FR_DD)), by = JID][, group := "advanced"]

  ## --- (F) 코호트 구성 -------------------------------------------------------
  if (REQUIRE_TREATMENT) {
    cohort <- rbind(early[,.(JID,index_date,group)], adv[,.(JID,index_date,group)])
  } else {
    ## 치료 요건 없이 'C34 환자 전체' : index = 연중 첫 C34 청구일
    firstdx <- lc[, .(index_date = min(RECU_FR_DD)), by=JID][, group := "any_c34"]
    ## 치료군 라벨은 있으면 덧입힘(없으면 any_c34)
    trt <- rbind(early[,.(JID,group)], adv[,.(JID,group)])[!duplicated(JID)]
    cohort <- merge(firstdx, trt, by="JID", all.x=TRUE, suffixes=c("",".trt"))
    cohort[!is.na(group.trt), group := group.trt][, group.trt := NULL]
  }
  cohort <- cohort[index_date %between% c(enroll_start, enroll_end)]
  cat(year, "- Enrollment[", ENROLL_MODE, "] 후보 N =", nrow(cohort),
      "| 조기:", sum(cohort$group=="early"),
      "진행성:", sum(cohort$group=="advanced"), "\n")

  ## --- (G) Look-back(1~3월) 제외기준 ----------------------------------------
  if (APPLY_WASHOUT) {
    lb_lc <- lc[RECU_FR_DD %between% c(lookback_start, lookback_end)]
    cohort <- cohort[!JID %in% unique(lb_lc$JID)]
  }
  other_ca_mid <- T40[substr(SICK_CD,1,1)=="C" & substr(SICK_CD,1,3)!="C34", MID]
  other_ca <- T20[MID %in% other_ca_mid & RECU_FR_DD %between% c(lookback_start, lookback_end), .(JID)]
  cohort <- cohort[!JID %in% unique(other_ca$JID)]
  cat(year, "- 제외기준 적용 후 최종 N =", nrow(cohort), "\n")

  ## --- (H) 공변량 -----------------------------------------------------------
  cohort <- merge(cohort, T20[,.(JID,SEX_TP_CD,AGG,YID,INSUP_TP_CD)][!duplicated(JID)],
                  by="JID", all.x=TRUE)

  if (requireNamespace("comorbidity", quietly = TRUE)) {
    library(comorbidity)
    lb_dx <- merge(T40[,.(MID,SICK_CD)],
                   T20[JID %in% cohort$JID, .(MID,JID,RECU_FR_DD)], by="MID")
    lb_dx <- lb_dx[RECU_FR_DD %between% c(lookback_start, lookback_end)]
    lb_dx[, SICK_CD4 := substr(SICK_CD,1,4)]
    if (nrow(lb_dx) > 0) {
      cci_raw <- comorbidity(x=lb_dx, id="JID", code="SICK_CD4",
                             map="charlson_icd10_quan", assign0=TRUE)
      cci_raw$CCI <- comorbidity::score(cci_raw, weights="charlson", assign0=TRUE)
      cohort <- merge(cohort, as.data.table(cci_raw)[,.(JID,CCI)], by="JID", all.x=TRUE)
    }
    if (!"CCI" %in% names(cohort)) cohort[, CCI := 0]
    cohort[is.na(CCI), CCI := 0]
    cohort[, CCI_cat := cut(CCI, breaks=c(-1,0,2,4,Inf), labels=c("0","1-2","3-4","5+"))]
  }

  idx_cost <- T20[JID %in% cohort$JID][order(JID, RECU_FR_DD)][, .SD[1], by=JID]
  cohort <- merge(cohort, idx_cost[,.(JID, index_cost=RVD_RPE_TAMT_AMT)], by="JID", all.x=TRUE)

  drug_type <- rbind(T53_lc[chemo|targeted|immuno,.(MID,chemo,targeted,immuno)],
                     T30_lc[chemo|targeted|immuno,.(MID,chemo,targeted,immuno)])
  drug_type <- merge(drug_type, T20[,.(MID,JID)], by="MID")
  drug_type <- drug_type[, .(any_immuno=any(immuno), any_targeted=any(targeted),
                             any_chemo=any(chemo)), by=JID]
  drug_type[, drug_class := fcase(any_immuno,"immuno", any_targeted,"targeted",
                                  any_chemo,"cytotoxic", default=NA_character_)]
  cohort <- merge(cohort, drug_type[,.(JID,drug_class)], by="JID", all.x=TRUE)

  ## --- (I) 요양기관현황 조인 -> 원정진료 변수 (FIX-4) ------------------------
  yk_file <- sprintf("sampling_nps_ykiho_%d.txt", year)
  if (file.exists(yk_file)) {
    YK <- safe_fread(yk_file, c("YID","SIDO_CD","RECU_CL_CD"))
    clean_na(YK, c("SIDO_CD","RECU_CL_CD"))
    cat(year, "- 요양기관현황 - 기관수:", uniqueN(YK$YID),
        "| SIDO_CD 결측:", round(mean(is.na(YK$SIDO_CD))*100,1), "%",
        "| RECU_CL_CD 분포:", paste(sort(unique(YK$RECU_CL_CD)), collapse=","), "\n")
    if (mean(is.na(YK$SIDO_CD)) > 0.5)
      message(sprintf("[경고] %s SIDO_CD 대부분 결측 - 컬럼명 확인 필요", year))

    ## index 치료기관의 시도 + 종별
    index_yid <- merge(cohort[,.(JID)], T20[,.(JID,YID)][!duplicated(JID)], by="JID", all.x=TRUE)
    index_yid <- merge(index_yid, YK, by="YID", all.x=TRUE)
    cohort <- merge(cohort, index_yid[,.(JID, index_sido=SIDO_CD, index_recu_cl=RECU_CL_CD)],
                    by="JID", all.x=TRUE)

    ## FIX-4: 거주지 대용 = '연중' '의원(41)+보건기관(71/72/73)' 외래의 최빈 시도
    ##  - 창을 연중으로 넓혀 결측 최소화
    ##  - 1차 진료(의원/보건) 기관은 거주지 근처에서 이용한다는 가정
    ##  ※ RECU_CL_CD 값은 보유 파일에서 반드시 확인 후 아래 primary_care 조정
    primary_care <- c("41","71","72","73")   # 의원 + 보건소/지소/진료소
    resid_visits <- T20[JID %in% cohort$JID, .(JID, YID)]
    resid_visits <- merge(resid_visits, YK, by="YID", all.x=TRUE)
    resid_visits <- resid_visits[RECU_CL_CD %in% primary_care & !is.na(SIDO_CD)]
    resid_sido <- resid_visits[, .N, by=.(JID,SIDO_CD)][order(JID,-N)][, .SD[1], by=JID]
    cohort <- merge(cohort, resid_sido[,.(JID, resid_sido=SIDO_CD)], by="JID", all.x=TRUE)

    ## 대체 대용: 1차 진료 방문이 전혀 없는 환자는 '비암(非C34) 외래 최빈 시도'로 보완
    need_fallback <- cohort[is.na(resid_sido), JID]
    if (length(need_fallback) > 0) {
      fb <- merge(T20[JID %in% need_fallback, .(JID,YID)], YK, by="YID", all.x=TRUE)
      fb <- fb[!is.na(SIDO_CD)][, .N, by=.(JID,SIDO_CD)][order(JID,-N)][, .SD[1], by=JID]
      cohort <- merge(cohort, fb[,.(JID, resid_sido_fb=SIDO_CD)], by="JID", all.x=TRUE)
      cohort[is.na(resid_sido), resid_sido := resid_sido_fb][, resid_sido_fb := NULL]
    }

    ## 다단계 원정진료 지표
    cohort[, `:=`(
      # (1) 시도 이탈
      travel_sido  = as.integer(!is.na(resid_sido) & !is.na(index_sido) &
                                  resid_sido != index_sido),
      # (2) 비수도권 거주 -> 수도권 치료
      travel_metro = as.integer(!is.na(resid_sido) & !is.na(index_sido) &
                                  !(resid_sido %in% metro_sido) & (index_sido %in% metro_sido)),
      # (3) 비수도권 거주 -> 수도권 '상급종합병원(11)' 치료  ← 권장 주지표
      travel_tertiary_metro = as.integer(!is.na(resid_sido) & !is.na(index_sido) &
                                  !(resid_sido %in% metro_sido) & (index_sido %in% metro_sido) &
                                  index_recu_cl == "11")
    )]
    ## 원본 호환용 별칭
    cohort[, `:=`(medical_travel = travel_sido, metro_travel = travel_metro)]
  } else {
    message(sprintf("[알림] %s 파일이 없어 원정진료 변수를 만들지 못했습니다.", yk_file))
    cohort[, `:=`(index_sido=NA_character_, resid_sido=NA_character_,
                  travel_sido=NA_integer_, travel_metro=NA_integer_,
                  travel_tertiary_metro=NA_integer_,
                  medical_travel=NA_integer_, metro_travel=NA_integer_)]
  }

  ## --- (J) 단기 결과(사망) + 관찰일수 ---------------------------------------
  death <- T20[DGRSLT_TP_CD == "4", .(death_date = min(RECU_FR_DD)), by=JID]
  cohort <- merge(cohort, death, by="JID", all.x=TRUE)
  cohort[, `:=`(
    fu_end = pmin(fifelse(is.na(death_date), followup_end, death_date), followup_end),
    event  = as.integer(!is.na(death_date) & death_date <= followup_end)
  )]
  cohort[, fu_days := as.numeric(fu_end - index_date)]
  cohort <- cohort[fu_days >= 0]

  cohort[, data_year := year]

  cat(year, "- 최종 반환 코호트 N =", nrow(cohort), "\n")
  return(cohort)
}

## ---------------------------------------------------------------------------
## 2. 2018 + 2019 각각 실행 후 풀링
## ---------------------------------------------------------------------------
years_to_run <- c(2018, 2019)
cohort_list <- lapply(years_to_run, build_year_cohort)

pooled_cohort <- rbindlist(cohort_list, fill = TRUE)
cat("\n=== 풀링 완료 ===\n")
print(pooled_cohort[, .N, by = data_year])
cat("travel_sido 사건 수:          ", sum(pooled_cohort$travel_sido, na.rm=TRUE), "\n")
cat("travel_metro 사건 수:         ", sum(pooled_cohort$travel_metro, na.rm=TRUE), "\n")
cat("travel_tertiary_metro 사건 수:", sum(pooled_cohort$travel_tertiary_metro, na.rm=TRUE), "\n")
cat("resid_sido 결측 비율:         ",
    round(mean(is.na(pooled_cohort$resid_sido))*100,1), "%\n")
cat("사망(event) 발생 수:          ", sum(pooled_cohort$event, na.rm=TRUE), "\n")

## ---------------------------------------------------------------------------
## 3. 저장
##    다변량 모형에는 반드시 factor(data_year) 를 보정변수로 포함할 것.
## ---------------------------------------------------------------------------
fwrite(pooled_cohort, "cohort_pooled_2018_2019.csv")
################################################################################
