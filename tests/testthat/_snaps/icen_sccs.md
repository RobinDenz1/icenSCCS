# constant basehaz

    Code
      summary(fit1)
    Output
      
      ──────────────────────────────────────────────────────────────
      Interval-censored Self-Controlled Case Series
      ──────────────────────────────────────────────────────────────
      Study information:
        Individuals:           779
        Exposure instances:    1720
        Event intervals:       826
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(IRR)    SE   IRR 95% CI lower 95% CI upper     z p-value
          0.760 0.154 2.139        1.582        2.892 4.943  <0.001
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1893.452
      ──────────────────────────────────────────────────────────────

---

    Code
      summary(fit2)
    Output
      
      ──────────────────────────────────────────────────────────────
      Interval-censored Self-Controlled Case Series
      ──────────────────────────────────────────────────────────────
      Study information:
        Individuals:           779
        Exposure instances:    1720
        Event intervals:       826
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(IRR)   IRR
          0.760 2.139
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1893.452
      ──────────────────────────────────────────────────────────────

---

    Code
      print(fit1)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 779, exposure instances = 1720, event intervals = 826
      
      Exposure effect: IRR = 2.139 (95% CI 1.582, 2.892), p < 0.001
      Optimization: converged (BFGS)
      

---

    Code
      print(fit2)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 779, exposure instances = 1720, event intervals = 826
      
      Exposure effect: IRR = 2.139
      Optimization: converged (BFGS)
      

---

    

---

    

# with piece-wise constant basehaz

    Code
      summary(fit1)
    Output
      
      ──────────────────────────────────────────────────────────────
      Interval-censored Self-Controlled Case Series
      ──────────────────────────────────────────────────────────────
      Study information:
        Individuals:           779
        Exposure instances:    1720
        Event intervals:       826
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(IRR)    SE   IRR 95% CI lower 95% CI upper     z p-value
          0.825 0.136 2.282        1.747        2.980 6.054  <0.001
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1885.559
      ──────────────────────────────────────────────────────────────

---

    Code
      summary(fit2)
    Output
      
      ──────────────────────────────────────────────────────────────
      Interval-censored Self-Controlled Case Series
      ──────────────────────────────────────────────────────────────
      Study information:
        Individuals:           779
        Exposure instances:    1720
        Event intervals:       826
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(IRR)    SE   IRR 95% CI lower 95% CI upper     z p-value
          0.761 0.156 2.139        1.576        2.904 4.877  <0.001
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1891.155
      ──────────────────────────────────────────────────────────────

---

    Code
      summary(fit3)
    Output
      
      ──────────────────────────────────────────────────────────────
      Interval-censored Self-Controlled Case Series
      ──────────────────────────────────────────────────────────────
      Study information:
        Individuals:           779
        Exposure instances:    1720
        Event intervals:       826
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(IRR)   IRR
          0.825 2.282
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1885.559
      ──────────────────────────────────────────────────────────────

---

    Code
      print(fit1)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 779, exposure instances = 1720, event intervals = 826
      
      Exposure effect: IRR = 2.282 (95% CI 1.747, 2.980), p < 0.001
      Optimization: converged (BFGS)
      

---

    Code
      print(fit2)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 779, exposure instances = 1720, event intervals = 826
      
      Exposure effect: IRR = 2.139 (95% CI 1.576, 2.904), p < 0.001
      Optimization: converged (BFGS)
      

---

    Code
      print(fit3)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 779, exposure instances = 1720, event intervals = 826
      
      Exposure effect: IRR = 2.282
      Optimization: converged (BFGS)
      

---

    

---

    

# with smooth basehaz

    Code
      summary(fit1)
    Output
      
      ──────────────────────────────────────────────────────────────
      Interval-censored Self-Controlled Case Series
      ──────────────────────────────────────────────────────────────
      Study information:
        Individuals:           779
        Exposure instances:    1720
        Event intervals:       826
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(IRR)    SE   IRR 95% CI lower 95% CI upper     z p-value
          0.792 0.154 2.207        1.633        2.982 5.152  <0.001
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1891.499
      ──────────────────────────────────────────────────────────────

---

    Code
      summary(fit2)
    Output
      
      ──────────────────────────────────────────────────────────────
      Interval-censored Self-Controlled Case Series
      ──────────────────────────────────────────────────────────────
      Study information:
        Individuals:           779
        Exposure instances:    1720
        Event intervals:       826
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(IRR)    SE   IRR 95% CI lower 95% CI upper     z p-value
          0.803 0.158 2.231        1.638        3.039 5.089  <0.001
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1890.535
      ──────────────────────────────────────────────────────────────

---

    Code
      summary(fit3)
    Output
      
      ──────────────────────────────────────────────────────────────
      Interval-censored Self-Controlled Case Series
      ──────────────────────────────────────────────────────────────
      Study information:
        Individuals:           779
        Exposure instances:    1720
        Event intervals:       826
        Risk period:           40
        Observation period:    [0, 1000]
      
      Estimation results:
      
       log(IRR)   IRR
          0.794 2.212
      
      Optimization:
        Method:                BFGS
        Status:                converged
        Log-likelihood:        -1890.810
      ──────────────────────────────────────────────────────────────

---

    Code
      print(fit1)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 779, exposure instances = 1720, event intervals = 826
      
      Exposure effect: IRR = 2.207 (95% CI 1.633, 2.982), p < 0.001
      Optimization: converged (BFGS)
      

---

    Code
      print(fit2)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 779, exposure instances = 1720, event intervals = 826
      
      Exposure effect: IRR = 2.231 (95% CI 1.638, 3.039), p < 0.001
      Optimization: converged (BFGS)
      

---

    Code
      print(fit3)
    Output
      
      Interval-censored Self-Controlled Case Series
      
      n = 779, exposure instances = 1720, event intervals = 826
      
      Exposure effect: IRR = 2.212
      Optimization: converged (BFGS)
      

---

    

---

    

---

    

