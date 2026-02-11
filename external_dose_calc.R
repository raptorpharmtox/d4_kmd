library(readxl)
library(ggplot2)
internal_external <- read_xlsx("internal_external_dose.xlsx")

ggplot(internal_external, aes(x=internal_dose, y=external_dose)) +
  geom_point()

loess_model <- loess(external_dose = internal_dose, internal_external, span = 0.80, degree=2)

pred_loess <- predict(loess_model, data.frame(internal_dose = internal_external$internal_dose), se=TRUE)

pred_loess_df <- data.frame(internal_dose = internal_external$internal_dose,
                            external_dose = pred_loess$fit,
                            upper_conf = pred_loess$fit + qt(0.975, pred_loess$df)*pred_loess$se.fit,
                            lower_conf = pred_loess$fit - qt(0.975, pred_loess$df)*pred_loess$se.fit)

ggplot(internal_external, aes(x=internal_dose, y=external_dose)) +
  geom_point() +
  geom_line(data = pred_loess_df, aes(x = internal_dose, y = external_dose)) +
  geom_line(data = pred_loess_df, aes(x = internal_dose, y = upper_conf)) +
  geom_line(data = pred_loess_df, aes(x = internal_dose, y = lower_conf))


pred_kmd <- predict(loess_model, data.frame(internal_dose = c(3, 6, 7)), se=TRUE)
pred_kmd

pred_kmd$fit + qt(0.95, pred_kmd$df)*pred_kmd$se.fit
pred_kmd$fit - qt(0.95, pred_kmd$df)*pred_kmd$se.fit
