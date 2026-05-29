import numpy as np
import matplotlib.pyplot as plt

# Parameters
from scipy.stats import chi2_contingency

total_patients = 134  # Total number of patients in the trial
observed_iRR_control = 0.70  # Observed iRR for the control group at interim analysis
# observed_iRR_experimental = 0.86  # Observed iRR for the experimental group at interim analysis
desired_iRR_experimental = 0.86  # Desired iRR for the experimental group by the end of the trial
n_simulations = 10000  # Number of simulations

# Initialize a counter for successful scenarios
success_count = 0

#
iRR_experimental_tested = np.arange(0.7, 0.95, 0.01)
probability_of_success = []
for observed_iRR_experimental in iRR_experimental_tested:

    # Perform simulations
    for _ in range(n_simulations):
        # Simulate the remaining patients in the control and experimental groups
        remaining_control_patients = total_patients // 2
        remaining_experimental_patients = total_patients // 2

        # Generate random responses based on observed proportions
        simulated_control_responses = np.random.choice([0, 1], size=remaining_control_patients,
                                                       p=[1 - observed_iRR_control, observed_iRR_control])
        simulated_experimental_responses = np.random.choice([0, 1], size=remaining_experimental_patients,
                                                            p=[1 - observed_iRR_experimental,
                                                               observed_iRR_experimental])

        # Calculate the response rate for the experimental group in this scenario
        simulated_iRR_experimental = np.mean(simulated_experimental_responses)

        # Check if the desired effect is achieved by the end of the trial
        if simulated_iRR_experimental >= desired_iRR_experimental:
            success_count += 1

    # Calculate the probability of success
    probability_of_success.append(100 * success_count / n_simulations)

# print(f"Estimated Probability of Success: {probability_of_success:.2%}")

# Figure
plt.figure(1)
plt.plot(iRR_experimental_tested, np.array(probability_of_success), marker='o', linestyle='-')
plt.grid(True)
plt.show()

#########
import scipy.stats as stats

# Input data
observed_responses = 25  # Replace with your observed responses
total_patients = 67  # Replace with the total number of patients at interim analysis
expected_response_rate = 0.70  # Replace with the expected response rate

# Compute the expected number of responses under the null hypothesis
expected_responses_null = total_patients * expected_response_rate

# Compute the Chi-squared statistic
chi_squared_stat = ((observed_responses - expected_responses_null) ** 2) / expected_responses_null

# Degrees of freedom (typically 1 for this test)
degrees_of_freedom = 1

# Compute the critical value using the Chi-squared distribution
alpha = 0.10  # Significance level (adjust as needed)
critical_value = stats.chi2.ppf(1 - alpha, df=degrees_of_freedom)

# Determine whether to stop or continue the trial based on the critical value
if chi_squared_stat > critical_value:
    print("Stop the trial for futility.")
else:
    print("Continue the trial.")

# Optional: Print the computed statistics
print(f"Chi-squared statistic: {chi_squared_stat}")
print(f"Critical value: {critical_value}")


# Compute chi2 test at interim analysis
total_patients = 67  # Total number of patients in the trial
observed_iRR_control = 0.70  # Observed iRR for the control group at interim analysis
observed_iRR_experimental = 0.86

chi2 = []
iRR_experimental_tested = np.arange(0.65, 0.95, 0.01)
for observed_iRR_experimental in iRR_experimental_tested:
    data = np.array([[round(33 * observed_iRR_control), round(33 * (1 - observed_iRR_control))],
                     [round(33 * observed_iRR_experimental), round(33 * (1 - observed_iRR_experimental))]])
    chi2.append(chi2_contingency(data).statistic)

# Plot
plt.figure(1)
plt.plot(100*iRR_experimental_tested, np.array(chi2), marker='o', linestyle='-')
plt.plot(100*iRR_experimental_tested, [critical_value] * len(iRR_experimental_tested))
plt.grid(True)
plt.xlabel('iRR in experimental arm (%)')
plt.ylabel('Chi-Square test')
plt.show()
