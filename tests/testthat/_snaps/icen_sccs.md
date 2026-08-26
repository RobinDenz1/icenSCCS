# constant basehaz

    Code
      summary(fit1)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           738
        Exposure instances:    605
        Event intervals:       776
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    SE    RR 95% CI lower 95% CI upper     z p-value
         1.018 0.178 2.768        1.952        3.925 5.712  <0.001
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1462.092
      

---

    Code
      summary(fit2)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           738
        Exposure instances:    605
        Event intervals:       776
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    RR
         1.018 2.768
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1462.092
      

---

    Code
      print(fit1)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 738, exposure instances = 605, event intervals = 776
      
      Exposure effect: RR = 2.768 (95% CI 1.952, 3.925), p < 0.001
      Optimization: converged (BFGS)
      

---

    Code
      print(fit2)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 738, exposure instances = 605, event intervals = 776
      
      Exposure effect: RR = 2.768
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
        Individuals:           738
        Exposure instances:    605
        Event intervals:       776
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    SE    RR 95% CI lower 95% CI upper     z p-value
         1.244 0.170 3.471        2.486        4.847 7.305  <0.001
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1452.532
      

---

    Code
      summary(fit2)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           738
        Exposure instances:    605
        Event intervals:       776
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    SE    RR 95% CI lower 95% CI upper     z p-value
         1.097 0.181 2.995        2.102        4.267 6.072  <0.001
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1458.204
      

---

    Code
      summary(fit3)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           738
        Exposure instances:    605
        Event intervals:       776
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    RR
         1.244 3.471
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1452.532
      

---

    Code
      print(fit1)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 738, exposure instances = 605, event intervals = 776
      
      Exposure effect: RR = 3.471 (95% CI 2.486, 4.847), p < 0.001
      Optimization: converged (BFGS)
      

---

    Code
      print(fit2)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 738, exposure instances = 605, event intervals = 776
      
      Exposure effect: RR = 2.995 (95% CI 2.102, 4.267), p < 0.001
      Optimization: converged (BFGS)
      

---

    Code
      print(fit3)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 738, exposure instances = 605, event intervals = 776
      
      Exposure effect: RR = 3.471
      Optimization: converged (BFGS)
      

---

    

---

    

# with smooth basehaz

    Code
      summary(fit1)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           738
        Exposure instances:    605
        Event intervals:       776
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    SE    RR 95% CI lower 95% CI upper     z p-value
         1.117 0.184 3.057        2.132        4.384 6.077  <0.001
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1458.386
      

---

    Code
      summary(fit2)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           738
        Exposure instances:    605
        Event intervals:       776
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    SE    RR 95% CI lower 95% CI upper     z p-value
         1.126 0.182 3.082        2.159        4.399 6.201  <0.001
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1458.032
      

---

    Code
      summary(fit3)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           738
        Exposure instances:    605
        Event intervals:       776
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    RR
         1.125 3.080
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1458.321
      

---

    Code
      print(fit1)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 738, exposure instances = 605, event intervals = 776
      
      Exposure effect: RR = 3.057 (95% CI 2.132, 4.384), p < 0.001
      Optimization: converged (BFGS)
      

---

    Code
      print(fit2)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 738, exposure instances = 605, event intervals = 776
      
      Exposure effect: RR = 3.082 (95% CI 2.159, 4.399), p < 0.001
      Optimization: converged (BFGS)
      

---

    Code
      print(fit3)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 738, exposure instances = 605, event intervals = 776
      
      Exposure effect: RR = 3.080
      Optimization: converged (BFGS)
      

---

    

---

    

---

    

