---

### 2. ไฟล์ `PCDS_analysis.do` (อัปเดตเพิ่ม `capture drop py_1000` และคอมเมนต์ส่วน Schoenfeld test แล้ว)

```stata
* PCDS NHES-IV statistical analysis
* See README.md for the required prepared analytic dataset.
version 16.0

assert _N == 8743
assert !missing(Time_year_survival)

* ==============================================================================
* 1. SURVEY DESIGN DECLARATION & SURVIVAL TIME SETUP
* ==============================================================================
* Specify complex survey design parameters (incorporating sampling weights, strata, and PSUs):
*   - Primary Sampling Unit (PSU): q_province
*   - Sampling Strata:             off_stratum1
*   - Sampling Weight:             off_weight
svyset q_province [pweight = off_weight], strata(off_stratum1) singleunit(centered)

* Verify active survey design settings
svydescribe

* Declare survival-time data structure with sampling weights:
*   - Follow-up duration (years):  Time_year_survival
*   - All-cause mortality event:   Mortality (1 = died, 0 = censored)
stset Time_year_survival [pweight = off_weight], failure(Mortality == 1)

* ==============================================================================
* 2A. SURVEY-WEIGHTED MEANS FOR CONTINUOUS VARIABLES (OVERALL & BY PHENOTYPE)
* ==============================================================================
* Age (years)
svy: mean dem_age, over(TFI_5gr)
svy: mean dem_age

* Years of education, BMI, gait speed, and walk rate
svy: mean edu_year, over(TFI_5gr)
svy: mean edu_year

svy: mean pe_bmi_2, over(TFI_5gr)
svy: mean pe_bmi_2

svy: mean gaitspeed_12567, over(TFI_5gr)
svy: mean gaitspeed_12567

svy: mean pe_fwalk_rate, over(TFI_5gr)
svy: mean pe_fwalk_rate

* Handgrip strength (overall and stratified by sex subpopulations)
svy: mean hand_grip, over(TFI_5gr)
svy: mean hand_grip

svy, subpop(if sex_gr==1): mean hand_grip, over(TFI_5gr)
svy, subpop(if sex_gr==1): mean hand_grip

svy, subpop(if sex_gr==2): mean hand_grip, over(TFI_5gr)
svy, subpop(if sex_gr==2): mean hand_grip

* Global cognitive score (MMSE) and domain-specific cognitive scores
svy: mean MMSE, over(TFI_5gr)
svy: mean MMSE

svy: mean LM_new, over(TFI_5gr)
svy: mean LM_new

svy: mean A_new, over(TFI_5gr)
svy: mean A_new

svy: mean L, over(TFI_5gr)
svy: mean L

svy: mean PM, over(TFI_5gr)
svy: mean PM

* Frailty index score (v1)
svy: mean v1, over(TFI_5gr)
svy: mean v1

* ==============================================================================
* 2B. SURVEY-WEIGHTED PROPORTIONS FOR CATEGORICAL VARIABLES (RAO-SCOTT CHI-SQUARE)
* ==============================================================================
* Sociodemographic and lifestyle variables (weighted column % and 95% CI)
svy: tabulate age_gr TFI_5gr, col percent se ci format(%6.2f)
svy: tabulate dem_sex TFI_5gr, col percent se ci format(%6.2f)
svy: tabulate w_index2_2 TFI_5gr, col percent se ci format(%6.2f)
svy: tabulate pa_inadq_2 TFI_5gr, col percent se ci format(%6.2f)

* Comorbidities, geriatric syndromes, functional impairment, and BMI categories
svy: tabulate Fi_HT TFI_5gr, col percent se ci format(%6.2f)
svy: tabulate Fi_DM TFI_5gr, col percent se ci format(%6.2f)
svy: tabulate Fi_CVA TFI_5gr, col percent se ci format(%6.2f)
svy: tabulate Fi_CKD TFI_5gr, col percent se ci format(%6.2f)
svy: tabulate FI_mood_2 TFI_5gr, col percent se ci format(%6.2f)
svy: tabulate FI_fall_2 TFI_5gr, col percent se ci format(%6.2f)
svy: tabulate impair_badl_gr TFI_5gr, col percent se ci format(%6.2f)
svy: tabulate impair_iadl_gr TFI_5gr, col percent se ci format(%6.2f)
svy: tabulate BMI_gr TFI_5gr, col percent se ci format(%6.2f)

* ==============================================================================
* 2C. OMNIBUS DESIGN-ADJUSTED WALD F-TESTS FOR CONTINUOUS VARIABLES (TABLE 1)
* ==============================================================================
* Age, education, BMI, gait speed, and walk rate
foreach var in dem_age edu_year pe_bmi_2 gaitspeed_12567 pe_fwalk_rate {
    svy: regress `var' i.TFI_5gr
    testparm i.TFI_5gr
}

* Handgrip strength (overall and stratified by sex subpopulations)
svy: regress hand_grip i.TFI_5gr
testparm i.TFI_5gr

svy, subpop(if sex_gr==1): regress hand_grip i.TFI_5gr
testparm i.TFI_5gr

svy, subpop(if sex_gr==2): regress hand_grip i.TFI_5gr
testparm i.TFI_5gr

* Global cognitive score, domain-specific cognitive scores, and Frailty Index
foreach var in MMSE LM_new A_new L PM v1 {
    svy: regress `var' i.TFI_5gr
    testparm i.TFI_5gr
}

* ==============================================================================
* 3A. UNWEIGHTED DESCRIPTIVE SUMMARY METRICS (Participants, Deaths, Follow-up, PY)
* ==============================================================================
* Number of participants (n) and deaths (n) by baseline phenotype
tab TFI_5gr
tab TFI_5gr Mortality

* Survey-weighted death percentages and 95% CIs by phenotype and overall
svy: tabulate Mortality TFI_5gr, col percent se ci format(%6.2f)

* Median follow-up duration, interquartile range (IQR), and total person-years
tabstat Time_year_survival, by(TFI_5gr) statistics(n p50 p25 p75 sum)

* ==============================================================================
* 3B. SURVEY-WEIGHTED MORTALITY RATES PER 1,000 PERSON-YEARS (95% CI)
* ==============================================================================
* Create person-years scaled per 1,000 person-years for rate estimation
capture drop py_1000
gen py_1000 = Time_year_survival / 1000

* Overall survey-weighted mortality rate
svy: ratio Mortality / py_1000

* Survey-weighted mortality rates stratified by baseline phenotype
svy: ratio Mortality / py_1000, over(TFI_5gr)

* ==============================================================================
* 3C. SURVEY-WEIGHTED COX PROPORTIONAL HAZARDS REGRESSION MODELS (HR, 95% CI)
* ==============================================================================
* Reference category: ib0.TFI_5gr (0 = Robust / Unimpaired)

* Unadjusted Model (baseline phenotype only)
svy: stcox ib0.TFI_5gr

* Model 1: Adjusted for age group, sex, and years of education
svy: stcox ib0.TFI_5gr i.age_gr i.sex_gr edu_year

* Model 2: Further adjusted for wealth index and inadequate physical activity
svy: stcox ib0.TFI_5gr i.age_gr i.sex_gr edu_year i.w_index2_2 i.pa_inadq_2

* ==============================================================================
* 4. SURVEY-WEIGHTED KAPLAN-MEIER SURVIVAL CURVES (FIGURE 2)
* ==============================================================================
* Step 1: Declare weighted survival setup and compute survey-weighted Kaplan-Meier
*         survivor functions (S(t)) across baseline phenotype groups
capture drop surv_w
stset Time_year_survival [pweight = off_weight], failure(Mortality == 1)
sts generate surv_w = s, by(TFI_5gr)

* Evaluate global group differences using a Cox-based comparison of survival across groups
sts test TFI_5gr, cox

* Step 2: Reset survival setup to unweighted so risktable() displays actual sample counts
stset Time_year_survival, failure(Mortality == 1)

* Step 3: Plot survey-weighted Kaplan-Meier curves (via addplot) with unweighted risk table
sts graph, by(TFI_5gr) ///
    tmax(6) ///
    plot1opts(lcolor(none)) plot2opts(lcolor(none)) plot3opts(lcolor(none)) ///
    plot4opts(lcolor(none)) plot5opts(lcolor(none)) ///
    addplot(line surv_w _t if TFI_5gr==0 & _t<=6, sort connect(stairstep) lcolor(navy) lwidth(medthick) || ///
            line surv_w _t if TFI_5gr==1 & _t<=6, sort connect(stairstep) lcolor(maroon) lwidth(medthick) || ///
            line surv_w _t if TFI_5gr==2 & _t<=6, sort connect(stairstep) lcolor(forest_green) lwidth(medthick) || ///
            line surv_w _t if TFI_5gr==3 & _t<=6, sort connect(stairstep) lcolor(dkorange) lwidth(medthick) || ///
            line surv_w _t if TFI_5gr==4 & _t<=6, sort connect(stairstep) lcolor(teal) lwidth(medthick)) ///
    legend(label(6 "Robust") ///
           label(7 "PD or CI alone") ///
           label(8 "PCDS") ///
           label(9 "Frailty without CI") ///
           label(10 "Frailty with CI") ///
           order(6 7 8 9 10) ///
           ring(0) pos(7) col(1) size(small) region(lcolor(none))) ///
    ylab(0.50(0.10)1.00, angle(0) format(%3.2f)) yscale(range(0.50 1.00)) ///
    ytitle("Overall Survival", size(medium)) ///
    xlab(0(1)6) xtitle("Time (years)", size(medium)) ///
    risktable(0(1)6, title("Number at risk", size(small)) ///
              order(1 "Robust" ///
                    2 "PD or CI alone" ///
                    3 "PCDS" ///
                    4 "Frailty without CI" ///
                    5 "Frailty with CI") ///
              size(vsmall)) ///
    graphregion(color(white)) bgcolor(white)

* ==============================================================================
* 5. SURVEY-WEIGHTED COX MODELS FOR SUPPLEMENTARY TABLE S3
* ==============================================================================
* Ensure survey-weighted survival setup is active
stset Time_year_survival [pweight = off_weight], failure(Mortality == 1)

* --- Supplementary Table S3: Alternative Frailty Index Operationalizations (Fully Adjusted Model 2) ---
* Primary 29-item TFI classification
svy: stcox ib0.TFI_5gr i.w_index2_2 i.pa_inadq_2 i.age_gr i.sex_gr edu_year

* Sensitivity Analysis 1: 27-item TFI classification (excluding reduced handgrip strength and reduced gait speed)
svy: stcox ib0.TFI_27item_5gr i.w_index2_2 i.pa_inadq_2 i.age_gr i.sex_gr edu_year

* Sensitivity Analysis 2: 19-item TFI classification (further excluding eight functional limitation items)
svy: stcox ib0.TFI_19item_5gr i.w_index2_2 i.pa_inadq_2 i.age_gr i.sex_gr edu_year

* ==============================================================================
* 6. PROPORTIONAL HAZARDS (PH) DIAGNOSTICS
* ==============================================================================
* 1. Ensure survey design and survival setup are consistent with Table 2 Model 2
svyset q_province [pweight = off_weight], strata(off_stratum1) singleunit(centered)
stset Time_year_survival [pweight = off_weight], failure(Mortality == 1)

* Preserve the dataset before splitting
preserve

* Generate a temporary ID for splitting
gen long id_temp = _n

* Re-declare survival setup with the new ID
svyset q_province [pweight = off_weight], strata(off_stratum1) singleunit(centered)
stset Time_year_survival [pweight = off_weight], id(id_temp) failure(Mortality == 1)

* Split the dataset at every observed failure time
stsplit, at(failures)

* Generate the natural logarithm of time
gen double log_t = ln(_t)

* Fit the survey-weighted Cox model with phenotype x log(time) interactions
svy: stcox ib0.TFI_5gr ib0.TFI_5gr#c.log_t i.age_gr i.sex_gr edu_year i.w_index2_2 i.pa_inadq_2

* Perform global design-adjusted Wald test for the interaction terms
testparm ib0.TFI_5gr#c.log_t

* Restore the original un-split dataset
restore

* Supplementary unweighted Schoenfeld residuals test
stset Time_year_survival, failure(Mortality == 1)
stcox ib0.TFI_5gr i.age_gr i.sex_gr edu_year i.w_index2_2 i.pa_inadq_2
estat phtest, detail
```[cite: 3]

---

### 3. วิธีอัปโหลดขึ้น GitHub และโหลด `.zip` ส่ง SNAPP (ไม่ต้องใช้คำสั่ง Git)

<Steps>
  <Step subtitle="1 นาที" title="สร้าง Repository ใหม่บน GitHub">
    ล็อกอินเข้า [github.com](https://github.com) คลิกปุ่ม **+** มุมขวาบน แล้วเลือก **New repository** ตั้งชื่อ (เช่น `PCDS-NHES4-Code`) เลือกเป็น **Public** แล้วกด **Create repository**
    *Verification:* หน้าเว็บจะพาเข้าสู่หน้า Repository ว่างๆ ที่มีลิงก์ให้สร้างหรืออัปโหลดไฟล์
  </Step>
  <Step subtitle="1 นาที" title="อัปโหลดไฟล์ทั้ง 2 ไฟล์">
    ในหน้า Repository ให้คลิกลิงก์ **uploading an existing file** จากนั้นลากไฟล์ `README.md` และ `PCDS_analysis.do` ที่เซฟไว้ลงไปในกรอบ แล้วกดปุ่มสีเขียว **Commit changes** ด้านล่าง
    *Verification:* หน้าหลักของ Repository จะแสดงชื่อไฟล์ทั้ง 2 ไฟล์ และแสดงเนื้อหาของ `README.md` จัดรูปแบบสวยงามอยู่ด้านล่าง
  </Step>
  <Step subtitle="30 วินาที" title="ดาวน์โหลดเป็น .zip เพื่อส่งในระบบ SNAPP">
    กดปุ่มสีเขียว **Code** มุมขวาบนของรายการไฟล์ แล้วเลือก **Download ZIP** คุณจะได้ไฟล์ `.zip` ที่มีทั้ง 2 ไฟล์พร้อมอัปโหลดเข้าช่อง **Supplementary** ในระบบ SNAPP ทันที (และสามารถนำลิงก์ GitHub ไปใส่ในหัวข้อ *Code Availability* ของเปเปอร์ได้ด้วยครับ)
    *Verification:* ได้ไฟล์ `.zip` ลงในเครื่อง เมื่อเปิดดูข้างในจะเห็น `README.md` และ `PCDS_analysis.do` ครบถ้วน
  </Step>
</Steps>

<ElicitationsGroup message="หากต้องการปรับแต่งเพิ่มเติมก่อนอัปโหลด:">
  <Elicitation label="เพิ่มตาราง Variable Definitions ใน README" query="ช่วยเพิ่มตาราง Variable Definitions (Data Dictionary) จากไฟล์ Word เดิมเข้าไปใน README.md ให้ด้วย"/>
  <Elicitation label="ร่างข้อความ Code Availability สำหรับเปเปอร์" query="ช่วยร่างประโยค Code Availability Statement ภาษาอังกฤษสำหรับใส่ในตัว Manuscript โดยอ้างอิงทั้งไฟล์ Supplementary .zip และ GitHub"/>
</ElicitationsGroup>
