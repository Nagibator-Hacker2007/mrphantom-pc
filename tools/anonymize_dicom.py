#!/usr/bin/env python3
"""Анонимизация DICOM-дисков (MRI) перед отправкой.

Запуск (Windows, PowerShell):
    pip install pydicom
    python anonymize_dicom.py "D:\\"  "anon_out"

Что делает:
  * читает ВСЕ файлы входной папки (расширение не важно, DICOMDIR пропускает);
  * оригиналы НЕ меняет, пишет копии в выходную папку;
  * заменяет имя/ID пациента на псевдоним P01, P02, ... (один пациент = один псевдоним);
  * удаляет дату рождения, адрес, телефоны, врачей, клинику, номера исследований;
  * сдвигает все даты на 1 января 2000 года (время обнуляет);
  * заменяет UID исследований/серий/снимков на новые (связи между снимками сохраняются);
  * удаляет приватные теги производителя (в них часто лежат личные данные);
  * технические параметры (TR, TE, шаг пикселя, толщина среза, ...) сохраняет.

Ключ соответствия (псевдоним <-> настоящее имя) пишется в файл KEY_НЕ_ОТПРАВЛЯТЬ.csv
в выходной папке. Его нельзя пересылать, лучше хранить отдельно или удалить.

Важно: скрипт не умеет стирать текст, «вшитый» в пиксели (надписи на картинке).
Перед отправкой откройте 2-3 снимка из каждой серии и убедитесь, что на них нет ФИО.
"""
import csv
import sys
import uuid
from pathlib import Path

try:
    import pydicom
    from pydicom.errors import InvalidDicomError
except ImportError:
    sys.exit("Нужен pydicom:  pip install pydicom")

# теги, которые удаляются целиком
REMOVE = [
    "PatientBirthTime", "PatientAddress", "PatientTelephoneNumbers", "PatientMotherBirthName",
    "OtherPatientIDs", "OtherPatientNames", "PatientComments", "PatientInsurancePlanCodeSequence",
    "MilitaryRank", "BranchOfService", "EthnicGroup", "Occupation", "AdditionalPatientHistory",
    "ReferringPhysicianName", "ReferringPhysicianAddress", "ReferringPhysicianTelephoneNumbers",
    "PerformingPhysicianName", "OperatorsName", "PhysiciansOfRecord", "NameOfPhysiciansReadingStudy",
    "RequestingPhysician", "InstitutionName", "InstitutionAddress", "InstitutionalDepartmentName",
    "StationName", "AccessionNumber", "StudyID", "RequestAttributesSequence",
    "DeviceSerialNumber", "StudyComments", "ImageComments", "AdmittingDiagnosesDescription",
]
# даты -> 20000101, время -> 000000
DATES = ["StudyDate", "SeriesDate", "AcquisitionDate", "ContentDate",
         "InstanceCreationDate", "PerformedProcedureStepStartDate"]
TIMES = ["StudyTime", "SeriesTime", "AcquisitionTime", "ContentTime", "InstanceCreationTime",
         "PerformedProcedureStepStartTime"]
UID_TAGS = ["StudyInstanceUID", "SeriesInstanceUID", "SOPInstanceUID", "FrameOfReferenceUID",
            "MediaStorageSOPInstanceUID"]

patients = {}      # (имя, ID, дата рождения) -> псевдоним
uidmap = {}        # старый UID -> новый UID


def new_uid(old):
    if old not in uidmap:
        uidmap[old] = "2.25." + str(uuid.uuid4().int)
    return uidmap[old]


def pseudonym(ds):
    key = (str(getattr(ds, "PatientName", "")), str(getattr(ds, "PatientID", "")),
           str(getattr(ds, "PatientBirthDate", "")))
    if key not in patients:
        patients[key] = "P%02d" % (len(patients) + 1)
    return patients[key]


def anonymize(ds, pid):
    ds.PatientName = pid
    ds.PatientID = pid
    ds.PatientBirthDate = ""
    for name in REMOVE:
        if name in ds:
            delattr(ds, name)
    for name in DATES:
        if name in ds:
            setattr(ds, name, "20000101")
    for name in TIMES:
        if name in ds:
            setattr(ds, name, "000000")
    ds.remove_private_tags()
    for name in UID_TAGS:
        if name in ds:
            setattr(ds, name, new_uid(str(getattr(ds, name))))
    if hasattr(ds, "file_meta") and "MediaStorageSOPInstanceUID" in ds.file_meta:
        ds.file_meta.MediaStorageSOPInstanceUID = new_uid(str(ds.file_meta.MediaStorageSOPInstanceUID))
    ds.PatientIdentityRemoved = "YES"
    ds.DeidentificationMethod = "pydicom script, tags removed, UIDs remapped"


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    src, dst = Path(sys.argv[1]), Path(sys.argv[2])
    dst.mkdir(parents=True, exist_ok=True)
    n_ok = n_skip = 0
    counters = {}
    for f in sorted(p for p in src.rglob("*") if p.is_file()):
        if f.name.upper() == "DICOMDIR" or f.suffix.lower() in (".exe", ".dll", ".html", ".htm", ".txt", ".inf", ".ini", ".xml", ".js", ".css", ".jpg", ".png"):
            n_skip += 1
            continue
        try:
            ds = pydicom.dcmread(str(f), force=False)
        except (InvalidDicomError, Exception):
            n_skip += 1
            continue
        if "PixelData" not in ds:
            n_skip += 1
            continue
        pid = pseudonym(ds)
        series = "S%03d" % int(getattr(ds, "SeriesNumber", 0) or 0)
        desc = "".join(c if c.isalnum() else "_" for c in str(getattr(ds, "SeriesDescription", "")))[:30]
        anonymize(ds, pid)
        folder = dst / pid / ("%s_%s" % (series, desc) if desc else series)
        folder.mkdir(parents=True, exist_ok=True)
        counters[folder] = counters.get(folder, 0) + 1
        ds.save_as(str(folder / ("IM%05d.dcm" % counters[folder])))
        n_ok += 1
    with open(dst / "KEY_НЕ_ОТПРАВЛЯТЬ.csv", "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh, delimiter=";")
        w.writerow(["pseudonym", "original_name", "original_id", "original_birth_date"])
        for (name, pid_, bd), p in patients.items():
            w.writerow([p, name, pid_, bd])
    print("Готово. Анонимизировано файлов: %d, пропущено (не снимки): %d, пациентов: %d" % (n_ok, n_skip, len(patients)))
    print("Результат:", dst)
    print("Ключ KEY_НЕ_ОТПРАВЛЯТЬ.csv не пересылать. Проверьте глазами, что на картинках нет вшитого текста с ФИО.")


if __name__ == "__main__":
    main()
