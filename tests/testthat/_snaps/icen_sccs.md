# constant basehaz

    Code
      summary(fit1)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           382
        Exposure instances:    320
        Event intervals:       382
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    SE    RR 95% CI lower 95% CI upper     z p-value
         0.992 0.249 2.698        1.657        4.392 3.991  <0.001
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -732.230
      

---

    Code
      summary(fit2)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           382
        Exposure instances:    320
        Event intervals:       382
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    RR
         0.992 2.698
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -732.230
      

---

    Code
      print(fit1)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 382, exposure instances = 320, event intervals = 382
      
      Exposure effect: RR = 2.698 (95% CI 1.657, 4.392), p < 0.001
      Optimization: converged (BFGS)
      

---

    Code
      print(fit2)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 382, exposure instances = 320, event intervals = 382
      
      Exposure effect: RR = 2.698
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
        Individuals:           382
        Exposure instances:    320
        Event intervals:       382
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    SE    RR 95% CI lower 95% CI upper     z p-value
         1.438 0.222 4.212        2.728        6.503 6.489  <0.001
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -717.489
      

---

    Code
      summary(fit2)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           382
        Exposure instances:    320
        Event intervals:       382
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    SE    RR 95% CI lower 95% CI upper     z p-value
         1.230 0.239 3.423        2.143        5.467 5.148  <0.001
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -723.133
      

---

    Code
      summary(fit3)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           382
        Exposure instances:    320
        Event intervals:       382
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    RR
         1.438 4.212
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -717.489
      

---

    Code
      print(fit1)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 382, exposure instances = 320, event intervals = 382
      
      Exposure effect: RR = 4.212 (95% CI 2.728, 6.503), p < 0.001
      Optimization: converged (BFGS)
      

---

    Code
      print(fit2)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 382, exposure instances = 320, event intervals = 382
      
      Exposure effect: RR = 3.423 (95% CI 2.143, 5.467), p < 0.001
      Optimization: converged (BFGS)
      

---

    Code
      print(fit3)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 382, exposure instances = 320, event intervals = 382
      
      Exposure effect: RR = 4.212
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
        Individuals:           382
        Exposure instances:    320
        Event intervals:       382
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    SE    RR 95% CI lower 95% CI upper     z p-value
         1.249 0.234 3.486        2.203        5.518 5.332  <0.001
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -723.420
      

---

    Code
      summary(fit2)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           382
        Exposure instances:    320
        Event intervals:       382
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    SE    RR 95% CI lower 95% CI upper     z p-value
         1.272 0.232 3.568        2.266        5.620 5.489  <0.001
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -722.167
      

---

    Code
      summary(fit3)
    Output
      
      ==============================================
      Interval-censored Self-Controlled Case Series
      ==============================================
      
      Study information:
        Individuals:           382
        Exposure instances:    320
        Event intervals:       382
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(RR)    RR
         1.227 3.411
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -723.464
      

---

    Code
      print(fit1)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 382, exposure instances = 320, event intervals = 382
      
      Exposure effect: RR = 3.486 (95% CI 2.203, 5.518), p < 0.001
      Optimization: converged (BFGS)
      

---

    Code
      print(fit2)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 382, exposure instances = 320, event intervals = 382
      
      Exposure effect: RR = 3.568 (95% CI 2.266, 5.620), p < 0.001
      Optimization: converged (BFGS)
      

---

    Code
      print(fit3)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 382, exposure instances = 320, event intervals = 382
      
      Exposure effect: RR = 3.411
      Optimization: converged (BFGS)
      

---

    

---

    

---

    

