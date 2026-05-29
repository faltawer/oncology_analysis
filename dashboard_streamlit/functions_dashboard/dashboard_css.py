import streamlit as st


def css_style():
    """Add css style"""
    st.markdown("""<style>
    
    span[data-baseweb="tag"][aria-label="AGuIX, close by backspace"],
    span[data-baseweb="tag"][aria-label="Experimental, close by backspace"],
        span[data-baseweb="tag"][aria-label="100 mg/kg, close by backspace"],
    span[data-baseweb="tag"][aria-label="Orange, close by backspace"] {
        background-color: rgba(255, 127, 14, 0.8); /* :orange */
    }
    [data-baseweb="tag"][aria-label="STUPP, close by backspace"],
    [data-baseweb="tag"][aria-label="Control, close by backspace"],
    [data-baseweb="tag"][aria-label="WBRT, close by backspace"],
    [data-baseweb="tag"][aria-label="Blue, close by backspace"] {
        background-color: rgba(59, 101, 142, 1) !important; /* Ensure this rule is applied */
    }

    span[data-baseweb="tag"][aria-label="50 mg/kg, close by backspace"],
    span[data-baseweb="tag"][aria-label="Red, close by backspace"] {
        background-color: rgba(214, 39, 40, 0.5); /* :red */
    }
    span[data-baseweb="tag"][aria-label="75 mg/kg, close by backspace"],
    span[data-baseweb="tag"][aria-label="Green, close by backspace"] {
        background-color: rgba(44, 160, 44, 0.5); /* :green */
    }
    span[data-baseweb="tag"][aria-label="15 mg/kg, close by backspace"],
    span[data-baseweb="tag"][aria-label="Purple, close by backspace"] {
        background-color: rgba(148, 103, 189, 0.5); /* :purple */
    }
    span[data-baseweb="tag"][aria-label="30 mg/kg, close by backspace"],
    span[data-baseweb="tag"][aria-label="Brown, close by backspace"] {
        background-color: rgba(140, 86, 75, 0.5); /* :brown */
    }
    span[data-baseweb="tag"][aria-label="Pink, close by backspace"] {
        background-color: rgba(227, 119, 194, 0.5); /* :pink */
    }
    span[data-baseweb="tag"][aria-label="Gray, close by backspace"] {
        background-color: rgba(127, 127, 127, 0.5); /* :gray */
    }
    span[data-baseweb="tag"][aria-label="Yellow, close by backspace"] {
        background-color: rgba(188, 189, 34, 0.5); /* :yellow */
    }
    span[data-baseweb="tag"][aria-label="Cyan, close by backspace"] {
        background-color: rgba(23, 190, 207, 0.5); /* :cyan */
    }
                </style>
                """, unsafe_allow_html=True)

    st.markdown(
        """
        <style>
        button[kind="primary"] {
            background: none!important;
            border: none;
            padding: 0!important;
            color: black !important;
            text-decoration: none;
            cursor: pointer;
            border: none !important;
        }
        button[kind="primary"]:hover {
            text-decoration: none;
            color: black !important;
        }
        button[kind="primary"]:focus {
            outline: none !important;
            box-shadow: none !important;
            color: black !important;
        }
        </style>
        """,
        unsafe_allow_html=True,
    )

    tooltip_style = """
    <style>
    div[data-baseweb="tooltip"] p {
        width: 400px !important;
        font-size: 18px !important;
        color: #3B658E !important;
    }
    </style>
    """
    st.markdown(tooltip_style, unsafe_allow_html=True)

    hide_main_content_style = """
                <style>
                .st-emotion-cache-1jicfl2 {
                     padding: 4rem 1rem 10rem;
                }
                </style>
                """
    st.markdown(hide_main_content_style, unsafe_allow_html=True)

    st.markdown(
        r"""
        <style>
        .stAppDeployButton {
                visibility: hidden;
            }
        </style>
        """, unsafe_allow_html=True
    )
    st.markdown(
        '''
        <style>
        .stMarkdownContainer {
            background-color: white;
            color: black; # Adjust this for expander header color
        }
           .st-emotion-cache-148zzix eqpbllx3{
            background-color: black ;
            color: black; # Expander content color
        }

        </style>
        ''',

        unsafe_allow_html=True
    )


    st.markdown(
        r"""
        <style>
        .st-emotion-cache-i51l4k p
    {
        font-size: 18px 
    }
            
        </style>
        """, unsafe_allow_html=True
    )



    return None
