import math

import scipy.stats as stats
import streamlit as st


def calculate_sample_size_ttest(alpha, power, effect_size):
    # Calculate critical value for the given alpha
    z_alpha = stats.norm.ppf(1 - alpha / 2)
    # Calculate critical value for the given power
    z_power = stats.norm.ppf(power)

    # Calculate required sample size
    sample_size = (2 * (z_alpha + z_power) ** 2) / effect_size ** 2
    return sample_size


def sample_size_calculator():
    # Sidebar inputs
    st.header('Input Parameters')
    with st.container(border=True):
        alpha = st.slider('Significance Level (α)', min_value=0.01, max_value=0.10, value=0.05, step=0.01)
        power = st.slider('Statistical Power (1 - β)', min_value=0.70, max_value=0.99, value=0.80, step=0.01)
        effect_size = st.slider('Expected Effect Size', min_value=0.1, max_value=2.0, value=0.5, step=0.1)

    # Calculate sample size
    sample_size = calculate_sample_size_ttest(alpha, power, effect_size)

    # Adjust for potential loss (adding 10%)
    sample_size_adjusted = math.ceil(sample_size * 1.1)

    # Display results

    # External CSS for styling
    def local_css(file_name):
        with open(file_name) as f:
            st.markdown(f"<style>{f.read()}</style>", unsafe_allow_html=True)

    local_css("./dashboard_streamlit/style.css")
    st.markdown(
        f'<div class="blockquote-wrapper"><div class="blockquote"><h1><span style="color:#3B658E">Required sample size: <span style="color:red;">{sample_size:.0f}</span></h1><h4>&mdash; Adjusted sample size with 10% loss: <span style="color:red;">{sample_size_adjusted}</em></h4></div></div>',
        unsafe_allow_html=True,
    )
    # st.markdown(
    #     f'<div class="result-frame">'
    #     f'<h2>Required sample size: <span style="color:red;">{sample_size:.0f}</span></h2>'
    #     f'<h2>Adjusted sample size with 10% loss: <span style="color:red;">{sample_size_adjusted}</span></h2>'
    #     f'</div>',
    #     unsafe_allow_html=True
    # )
    st.info("""
    This app calculates the required sample size for a study using an independent samples t-test.
    - **Significance Level (α)**: The probability of rejecting the null hypothesis when it is true (Type I error). Commonly set at 0.05.
    - **Statistical Power (1 - β)**: The probability of correctly rejecting the null hypothesis when it is false (i.e., detecting an effect if there is one). Commonly set at 0.80.
    - **Expected Effect Size**: The standardized difference between the means of the two groups you expect to detect. Larger effect sizes require smaller sample sizes.
    - **Statistical Test**: For this app, we use the independent samples t-test, which compares the means of two independent groups to determine if they are significantly different from each other.
    - **Adjusted Sample Size**: The calculated sample size is increased by 10% to account for potential loss of participants during the study.
    """, icon='ℹ️')
    # source for the design https://codepen.io/jupago/pen/GPxqLX

    # ---------------- Custom CSS ----------------

    css = """
    <style>
    .result-frame {
        border: 2px solid red;
        padding: 10px;
        margin: 20px 0;
        border-radius: 10px;
        background-color: #f9f9f9;
    }
    </style>
    """

    st.markdown(css, unsafe_allow_html=True)
