# constant basehaz

    Code
      summary(fit1)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           757
        Exposure instances:    624
        Event intervals:       757
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    SE    RR 95% CI lower 95% CI upper     z p-value
         1.016 0.181 2.763        1.940        3.937 5.628  <0.001
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1427.804
      

---

    Code
      summary(fit2)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           757
        Exposure instances:    624
        Event intervals:       757
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    RR
         1.016 2.763
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1427.804
      

---

    Code
      print(fit1)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 757, exposure instances = 624, event intervals = 757
      
      Exposure effect: RR = 2.763 (95% CI 1.940, 3.937), p < 0.001
      Optimization: converged (BFGS)
      

---

    Code
      print(fit2)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 757, exposure instances = 624, event intervals = 757
      
      Exposure effect: RR = 2.763
      Optimization: converged (BFGS)
      

---

    

---

    

# with piece-wise constant basehaz

    Code
      summary(fit1)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           757
        Exposure instances:    624
        Event intervals:       757
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    SE    RR 95% CI lower 95% CI upper     z p-value
         1.216 0.211 3.373        2.232        5.099 5.769  <0.001
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1415.419
      

---

    Code
      summary(fit2)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           757
        Exposure instances:    624
        Event intervals:       757
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    SE    RR 95% CI lower 95% CI upper     z p-value
         1.012 0.189 2.751        1.898        3.987 5.343  <0.001
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1423.150
      

---

    Code
      summary(fit3)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           757
        Exposure instances:    624
        Event intervals:       757
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    RR
         1.216 3.373
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1415.419
      

---

    Code
      print(fit1)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 757, exposure instances = 624, event intervals = 757
      
      Exposure effect: RR = 3.373 (95% CI 2.232, 5.099), p < 0.001
      Optimization: converged (BFGS)
      

---

    Code
      print(fit2)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 757, exposure instances = 624, event intervals = 757
      
      Exposure effect: RR = 2.751 (95% CI 1.898, 3.987), p < 0.001
      Optimization: converged (BFGS)
      

---

    Code
      print(fit3)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 757, exposure instances = 624, event intervals = 757
      
      Exposure effect: RR = 3.373
      Optimization: converged (BFGS)
      

---

    

---

    

# with smooth constant basehaz

    Code
      summary(fit1)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           757
        Exposure instances:    624
        Event intervals:       757
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    SE    RR 95% CI lower 95% CI upper     z p-value
         1.037 0.192 2.820        1.936        4.106 5.405  <0.001
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1424.671
      

---

    Code
      summary(fit2)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           757
        Exposure instances:    624
        Event intervals:       757
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    SE    RR 95% CI lower 95% CI upper     z p-value
         1.049 0.190 2.855        1.968        4.143 5.523  <0.001
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1423.748
      

---

    Code
      summary(fit3)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           757
        Exposure instances:    624
        Event intervals:       757
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    RR
         1.046 2.845
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1424.339
      

---

    Code
      print(fit1)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 757, exposure instances = 624, event intervals = 757
      
      Exposure effect: RR = 2.820 (95% CI 1.936, 4.106), p < 0.001
      Optimization: converged (BFGS)
      

---

    Code
      print(fit2)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 757, exposure instances = 624, event intervals = 757
      
      Exposure effect: RR = 2.855 (95% CI 1.968, 4.143), p < 0.001
      Optimization: converged (BFGS)
      

---

    Code
      print(fit3)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 757, exposure instances = 624, event intervals = 757
      
      Exposure effect: RR = 2.845
      Optimization: converged (BFGS)
      

---

    

---

    

---

    

