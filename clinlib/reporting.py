import os
from os import path
from fpdf import FPDF
import datetime


class Report(FPDF):
    font = 'Helvetica'
    nb_chapter = 0
    nb_section = 0
    nb_image = 0

    def init(self, name='REPORT'):
        self.set_auto_page_break(self, margin=15)
        self.add_page()
        self.set_font(self.font, 'B', size=20)
        self.cell(200, 10, txt=name, ln=1, align='C')
        self.set_font(self.font, 'I', size=12)
        self.cell(200, 10, txt='Date: ' + str(datetime.date.today()), ln=1, align='C')
        self.ln(5)

    def header(self):
        filename = path.join(path.dirname(path.realpath(__file__)), 'logo_nht.png')
        if path.exists(filename):
            self.image(filename, 170, 6, 33)
            self.set_font(self.font, size=12)
            self.set_text_color(105, 105, 105)
            self.cell(200, 8, 'CONFIDENTIAL', 0, 0, 'C')
            self.ln(8)

    def footer(self):
        self.set_y(-15)
        self.set_font(self.font, 'I', 8)
        self.set_text_color(105, 105, 105)
        self.cell(0, 10, 'Page ' + str(self.page_no()), 0, 0, 'C')

    def add_indentation(self, length=10):
        self.cell(length, 0)

    def add_chapter(self, name='New chapter'):
        if self.nb_chapter > 0:
            self.add_page()
        else:
            self.ln(10)
        self.set_font(self.font, 'B', size=16)
        self.nb_chapter += 1
        self.nb_section = 0
        self.cell(0, 8, txt=str(self.nb_chapter) + '. ' + name, ln=1, align='L')

    def add_section(self, name='New section'):
        if self.nb_section > 0:
            self.ln(4)
        self.set_font(self.font, size=14)
        self.nb_section += 1
        self.add_indentation(10)
        self.cell(0, 8, txt=str(self.nb_chapter) + '.' + str(self.nb_section) + '. ' + name, ln=1, align='L')

    def add_subsection(self, name='New subsection'):
        self.set_font(self.font, size=12)
        self.add_indentation(15)
        self.cell(0, 8, txt='- ' + name + ':', ln=1, align='L')

    def add_text(self, text):
        """
        :rtype: object
        """
        self.set_font(self.font, size=10)
        self.multi_cell(0, 5, txt=text)
        self.ln(1)

    def add_image(self, filename, align='C', w=180):
        if os.path.isfile(filename):
            if align == 'C':
                self.add_indentation((185 - w) / 2)
            self.image(filename, w=w)
            self.nb_image += 1
            self.set_text_color(105, 105, 105)
            self.set_font(self.font, 'I', size=8)
            self.ln(2)
            self.cell(0, 0, txt='Figure %s' % self.nb_image, align='C')
            self.ln(5)
            self.set_text_color(0, 0, 0)

    def save(self, filename='REPORT.pdf'):
        self.output(filename)
